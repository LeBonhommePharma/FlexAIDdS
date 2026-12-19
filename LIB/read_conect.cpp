#include "flexaid.h"
#include <algorithm>
#include <cstring>
/******************************************************************************
 * SUBROUTINE read_conect reads the conectivity data present in the PDB file
 * in case such information is present.
 ******************************************************************************/
void read_conect(FA_Global* FA,atom** atoms,char line[]){
    if (!FA || !atoms || !(*atoms) || !FA->num_atm || !line) return;

    // Standard PDB CONECT record:
    //   cols  1- 6: "CONECT"
    //   cols  7-11: serial number of atom (%5d)
    //   cols 12-16, 17-21, 22-26, 27-31: up to 4 covalently bonded atom serials (%5d each)
    const size_t len = strlen(line);
    if (len < 11) return;

    char number[6];
    memcpy(number, line + 6, 5);
    number[5] = '\0';
    int atm = 0;
    if (sscanf(number, "%d", &atm) != 1) return;
    if (atm <= 0 || atm >= MAX_ATOM_NUMBER) return;
    const int atm_idx = FA->num_atm[atm];
    if (atm_idx <= 0 || atm_idx > FA->atm_cnt) return;

    // Trim trailing newline/CR before slicing 5-char partner columns
    size_t eff_len = len;
    while (eff_len > 0 && (line[eff_len - 1] == '\n' || line[eff_len - 1] == '\r')) {
        --eff_len;
    }
    if (eff_len <= 11) return;

    const size_t max_partners = std::min<size_t>((eff_len - 11) / 5, 4);
    int tmp[4] = {0, 0, 0, 0};
    for (size_t i = 0; i < max_partners; ++i) {
        memcpy(number, line + 11 + i * 5, 5);
        number[5] = '\0';
        int partner = 0;
        if (sscanf(number, "%d", &partner) == 1) {
            tmp[i] = partner;
        }
    }

    // atom_struct::bond[7]: bond[0] is total count (0..6), bond[1..6] are atom indices.
    constexpr int kMaxBondSlots = 6;
    for (size_t i = 0; i < max_partners; ++i) {
        const int partner_serial = tmp[i];
        if (partner_serial <= 0 || partner_serial >= MAX_ATOM_NUMBER) continue;
        const int partner_idx = FA->num_atm[partner_serial];
        if (partner_idx <= 0 || partner_idx > FA->atm_cnt || partner_idx == atm_idx) continue;

        int& nbonds = (*atoms)[atm_idx].bond[0];
        if (nbonds < 0) nbonds = 0;
        if (nbonds > kMaxBondSlots) nbonds = kMaxBondSlots;

        bool already_bound = false;
        for (int j = 1; j <= nbonds; ++j) {
            if ((*atoms)[atm_idx].bond[j] == partner_idx) {
                already_bound = true;
                break;
            }
        }

        if (!already_bound && nbonds < kMaxBondSlots) {
            ++nbonds;
            (*atoms)[atm_idx].bond[nbonds] = partner_idx;
        }
    }
}
