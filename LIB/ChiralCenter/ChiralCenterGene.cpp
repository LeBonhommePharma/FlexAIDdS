// ChiralCenterGene.cpp — chiral stereocenter gene implementation
// Eigen is used for 3D vector arithmetic in invert_center() (proper reflection
// through a plane spanned by three substituent vectors).
#include "ChiralCenterGene.h"

#include "../flexaid.h"
#include "../RngSeed.h"

#include <Eigen/Dense>
#include <Eigen/Geometry>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <queue>
#include <random>
#include <sstream>
#include <numeric>
#include <unordered_set>

namespace chiral {

static std::mt19937& rng() {
    return flexaids_rng::lazy_thread_rng(0xC417A1ULL);
}

// ─── detect_stereocenters ────────────────────────────────────────────────────
// Heuristic: sp3 carbon with 4 substituents of distinct atom types.
// Full CIP priority assignment requires the complete bond graph — here we
// identify candidate centers by valence and SYBYL atom type comparison.
std::vector<ChiralCenter> detect_stereocenters(const atom* atoms, int n_atoms) {
    std::vector<ChiralCenter> centers;
    if (!atoms || n_atoms <= 0) return centers;

    for (int i = 0; i < n_atoms; ++i) {
        // Check for sp3 carbon (element "C ") with 4 neighbours
        const char* elem = atoms[i].element;
        if (elem[0] != 'C' && elem[0] != 'c') continue;

        // Count bonded neighbours via FlexAID's bond[] convention:
        // bond[0] stores the bond count (0..6); bonded atom indices are in bond[1..bond[0]].
        int n_bonds = 0;
        int substituents[4] = {-1, -1, -1, -1};
        const int nb = std::min(std::max(atoms[i].bond[0], 0), 6);
        for (int b = 1; b <= nb && n_bonds < 4; ++b) {
            int bidx = atoms[i].bond[b];
            if (bidx >= 0 && bidx < n_atoms && bidx != i) {
                substituents[n_bonds++] = bidx;
            }
        }

        if (n_bonds == 4) {
            // Verify all four substituents are distinct by atom type
            bool all_distinct = true;
            for (int a = 0; a < 4 && all_distinct; ++a)
                for (int b = a + 1; b < 4 && all_distinct; ++b)
                    if (atoms[substituents[a]].type == atoms[substituents[b]].type)
                        all_distinct = false;

            if (all_distinct) {
                ChiralCenter c;
                c.central_atom_idx = i;
                for (int k = 0; k < 4; ++k) c.substituent_indices[k] = substituents[k];
                c.assigned  = Chirality::R; // default to R; GA samples inversion
                c.reference = Chirality::Unknown;
                centers.push_back(c);
            }
        }
    }
    return centers;
}

// ─── ChiralCenterGene ────────────────────────────────────────────────────────

ChiralCenterGene::ChiralCenterGene(std::vector<ChiralCenter> centers)
    : centers_(std::move(centers)) {}

void ChiralCenterGene::mutate(double inversion_prob) {
    std::uniform_real_distribution<double> roll(0.0, 1.0);
    std::uniform_int_distribution<int> pick(0, (int)centers_.size() - 1);

    if (centers_.empty()) return;

    for (auto& c : centers_) {
        if (roll(rng()) < inversion_prob) {
            // Invert R→S or S→R
            c.assigned = (c.assigned == Chirality::R) ? Chirality::S : Chirality::R;
        }
    }
}

void ChiralCenterGene::crossover(ChiralCenterGene& other) {
    if (centers_.size() != other.centers_.size() || centers_.empty()) return;
    size_t pt = std::uniform_int_distribution<size_t>(0, centers_.size() - 1)(rng());
    for (size_t i = pt; i < centers_.size(); ++i)
        std::swap(centers_[i].assigned, other.centers_[i].assigned);
}

void ChiralCenterGene::set(int i, Chirality c) {
    centers_.at(i).assigned = c;
}

Chirality ChiralCenterGene::get(int i) const {
    return centers_.at(i).assigned;
}

double ChiralCenterGene::inversion_energy(double k_inv) const {
    double penalty = 0.0;
    for (const auto& c : centers_) {
        if (c.reference != Chirality::Unknown && c.assigned != c.reference)
            penalty += k_inv;
    }
    return penalty;
}

void ChiralCenterGene::apply(atom* atoms) const {
    if (!atoms) return;
    for (const auto& c : centers_) {
        // Inversion is handled by comparing current vs target chirality.
        // If the current geometry in atoms[] was built with default R,
        // and the gene says S, we perform a reflection of two substituents.
        // This calls invert_center() which swaps the Cartesian coordinates
        // of substituents 0 and 1 (a valid tetrahedral inversion).
        if (c.assigned == Chirality::S) {
            invert_center(atoms, c.central_atom_idx);
        }
    }
}

void ChiralCenterGene::invert_center(atom* atoms, int cidx) const {
    if (!atoms || cidx < 0) return;
    for (const auto& c : centers_) {
        if (c.central_atom_idx != cidx) continue;
        const int subs[4] = {
            c.substituent_indices[0],
            c.substituent_indices[1],
            c.substituent_indices[2],
            c.substituent_indices[3]
        };
        if (subs[0] < 0 || subs[1] < 0 || subs[2] < 0 || subs[3] < 0) return;

        using Vec3 = Eigen::Vector3f;
        const Vec3 origin(atoms[cidx].coor[0], atoms[cidx].coor[1], atoms[cidx].coor[2]);

        // Collect substituent subtree rooted at `root` without crossing `cidx`.
        auto collect_subtree = [&](int root) -> std::unordered_set<int> {
            std::unordered_set<int> visited;
            std::queue<int> q;
            visited.insert(root);
            q.push(root);
            while (!q.empty()) {
                int u = q.front();
                q.pop();
                const int nb = std::min(std::max(atoms[u].bond[0], 0), 6);
                for (int b = 1; b <= nb; ++b) {
                    int v = atoms[u].bond[b];
                    if (v < 0 || v == cidx) continue;
                    if (visited.insert(v).second) q.push(v);
                }
            }
            return visited;
        };

        std::unordered_set<int> subtrees[4];
        for (int k = 0; k < 4; ++k) subtrees[k] = collect_subtree(subs[k]);

        // Find an acyclic disjoint pair (p, q) whose subtrees do not touch each other
        // or the remaining two substituents. Prefer (0, 3) when disjoint.
        // Never tear covalent bonds in a ring if no acyclic pair exists (e.g. bridgehead).
        const int candidate_pairs[6][2] = {{0, 3}, {0, 1}, {0, 2}, {1, 2}, {1, 3}, {2, 3}};
        int p = -1, q = -1;
        for (const auto& pair : candidate_pairs) {
            const int a = pair[0], b = pair[1];
            bool ok = true;
            for (int other = 0; other < 4 && ok; ++other) {
                if (other == a || other == b) continue;
                if (subtrees[a].count(subs[other]) || subtrees[b].count(subs[other])) {
                    ok = false;
                }
            }
            if (ok) {
                for (int idx : subtrees[a]) {
                    if (subtrees[b].count(idx)) {
                        ok = false;
                        break;
                    }
                }
            }
            if (ok) {
                p = a;
                q = b;
                break;
            }
        }
        if (p < 0 || q < 0) {
            // Ring-locked stereocenter: cannot swap two branches without shearing ring bonds.
            return;
        }

        Vec3 vp(atoms[subs[p]].coor[0] - origin[0],
                atoms[subs[p]].coor[1] - origin[1],
                atoms[subs[p]].coor[2] - origin[2]);
        Vec3 vq(atoms[subs[q]].coor[0] - origin[0],
                atoms[subs[q]].coor[1] - origin[1],
                atoms[subs[q]].coor[2] - origin[2]);
        const float np = vp.norm();
        const float nq = vq.norm();
        if (np < 1e-6f || nq < 1e-6f) return;

        // Swap the two branches via PROPER SO(3) rigid rotations (det = +1):
        // aligns branch p's bond vector onto branch q's bond axis and vice versa.
        // Unlike Householder reflection (det = -1), proper rotations preserve the
        // exact R/S handedness of every descendant stereocenter inside both branches
        // while inverting chirality solely at `cidx`.
        const Eigen::Quaternionf rot_p_to_q =
            Eigen::Quaternionf::FromTwoVectors(vp / np, vq / nq);
        const Eigen::Quaternionf rot_q_to_p =
            Eigen::Quaternionf::FromTwoVectors(vq / nq, vp / np);

        auto rotate_subtree = [&](const std::unordered_set<int>& branch,
                                  const Eigen::Quaternionf& rot) {
            for (int idx : branch) {
                Vec3 v(atoms[idx].coor[0] - origin[0],
                       atoms[idx].coor[1] - origin[1],
                       atoms[idx].coor[2] - origin[2]);
                Vec3 vr = rot * v;
                atoms[idx].coor[0] = origin[0] + vr[0];
                atoms[idx].coor[1] = origin[1] + vr[1];
                atoms[idx].coor[2] = origin[2] + vr[2];
            }
        };

        rotate_subtree(subtrees[p], rot_p_to_q);
        rotate_subtree(subtrees[q], rot_q_to_p);
        return;
    }
}

double ChiralCenterGene::compute_entropy(
    const std::vector<ChiralCenterGene>& population)
{
    if (population.empty()) return 0.0;
    size_t n_centers = population[0].size();
    if (n_centers == 0) return 0.0;

    double total_H = 0.0;
    for (size_t ci = 0; ci < n_centers; ++ci) {
        int count_R = 0, count_S = 0;
        for (const auto& ind : population) {
            if ((int)ci < ind.size()) {
                if (ind.centers_[ci].assigned == Chirality::R) ++count_R;
                else if (ind.centers_[ci].assigned == Chirality::S) ++count_S;
            }
        }
        int total = count_R + count_S;
        if (total == 0) continue;

        double pH = 0.0;
        const double log2_inv = 1.0 / std::log(2.0);
        auto add_term = [&](int c) {
            if (c > 0) { double p = (double)c / total; pH -= p * std::log(p) * log2_inv; }
        };
        add_term(count_R);
        add_term(count_S);
        total_H += pH;
    }
    return total_H / static_cast<double>(n_centers);
}

std::string ChiralCenterGene::to_string() const {
    std::ostringstream oss;
    oss << "ChiralGene[";
    for (size_t i = 0; i < centers_.size(); ++i) {
        oss << (centers_[i].assigned == Chirality::R ? 'R' : 'S');
        if (i + 1 < centers_.size()) oss << ',';
    }
    oss << "]";
    return oss.str();
}

} // namespace chiral
