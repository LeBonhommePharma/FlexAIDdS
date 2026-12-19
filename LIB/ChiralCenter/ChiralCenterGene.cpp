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
        int s0 = c.substituent_indices[0];
        int s1 = c.substituent_indices[1];
        int s2 = c.substituent_indices[2];
        int s3 = c.substituent_indices[3];
        if (s0 < 0 || s1 < 0 || s2 < 0 || s3 < 0) return;

        // Proper tetrahedral inversion via Householder reflection through the
        // plane spanned by (v1, v2) relative to the chiral center:
        // reflecting BOTH substituent subtrees (s0 and s3) swaps them across the
        // (s1, s2) bisector plane without colliding s0 onto s3 and preserves all
        // internal bond lengths and angles within each subtree.
        using Vec3 = Eigen::Vector3f;

        Vec3 origin(atoms[cidx].coor[0], atoms[cidx].coor[1], atoms[cidx].coor[2]);
        Vec3 v1(atoms[s1].coor[0] - origin[0],
                atoms[s1].coor[1] - origin[1],
                atoms[s1].coor[2] - origin[2]);
        Vec3 v2(atoms[s2].coor[0] - origin[0],
                atoms[s2].coor[1] - origin[1],
                atoms[s2].coor[2] - origin[2]);

        Vec3 normal = v1.cross(v2);
        float norm  = normal.norm();
        if (norm < 1e-6f) return;
        normal /= norm;

        // Collect substituent subtrees rooted at s0 and s3 without crossing cidx.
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

        auto sub0 = collect_subtree(s0);
        auto sub3 = collect_subtree(s3);

        // If s0 and s3 are connected via a ring bypassing cidx, check disjointness:
        // do not shear a ring; fall back cleanly only if disjoint from s1/s2.
        bool disjoint = true;
        for (int idx : sub0) {
            if (idx == s1 || idx == s2 || sub3.count(idx)) {
                disjoint = false;
                break;
            }
        }
        if (disjoint) {
            for (int idx : sub3) {
                if (idx == s1 || idx == s2) {
                    disjoint = false;
                    break;
                }
            }
        }

        auto reflect_atom = [&](int idx) {
            Vec3 v(atoms[idx].coor[0] - origin[0],
                   atoms[idx].coor[1] - origin[1],
                   atoms[idx].coor[2] - origin[2]);
            Vec3 vr = v - 2.0f * v.dot(normal) * normal;
            atoms[idx].coor[0] = origin[0] + vr[0];
            atoms[idx].coor[1] = origin[1] + vr[1];
            atoms[idx].coor[2] = origin[2] + vr[2];
        };

        if (disjoint) {
            for (int idx : sub0) reflect_atom(idx);
            for (int idx : sub3) reflect_atom(idx);
        } else {
            // Cyclic fallback: reflect only the two immediate substituents so s0/s3 swap
            // without corrupting the ring bridge.
            reflect_atom(s0);
            reflect_atom(s3);
        }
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
