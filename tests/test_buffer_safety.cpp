// test_buffer_safety.cpp — regression tests for bounded legacy config parsing.

#include <gtest/gtest.h>

#include "flexaid.h"
#include "read_input_utils.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

// test_buffer_safety links only GTest::gtest_main (no fileio.cpp), so provide
// a minimal Terminate() stub to compile and exercise the real read_coor().
[[noreturn]] void Terminate(int status) {
    throw std::runtime_error("Terminate(" + std::to_string(status) + ")");
}

#include "../LIB/read_coor.cpp"

namespace {

struct ReadCoorFixture {
    FA_Global FA{};
    atom* atoms = nullptr;
    resid* residue = nullptr;
    char resnumold[5] = "-999";

    ReadCoorFixture() {
        FA.MIN_NUM_ATOM = 16;
        FA.MIN_NUM_RESIDUE = 8;
        FA.MIN_ROTAMER = 1;
        FA.MIN_FLEX_BONDS = 5;
        FA.ntypes = 40;
        FA.num_atm = static_cast<int*>(std::calloc(MAX_ATOM_NUMBER, sizeof(int)));
        atoms = static_cast<atom*>(std::calloc(FA.MIN_NUM_ATOM, sizeof(atom)));
        residue = static_cast<resid*>(std::calloc(FA.MIN_NUM_RESIDUE, sizeof(resid)));
        residue[0].fatm = static_cast<int*>(std::calloc(1, sizeof(int)));
        residue[0].latm = static_cast<int*>(std::calloc(1, sizeof(int)));
        std::strcpy(residue[0].name, "   ");
    }

    ~ReadCoorFixture() {
        for (int r = 0; r <= FA.res_cnt; ++r) {
            std::free(residue[r].fatm);
            std::free(residue[r].latm);
            std::free(residue[r].bond);
        }
        std::free(FA.num_atm);
        std::free(atoms);
        std::free(residue);
    }
};

}  // namespace

TEST(BufferSafety, LongConfigValueIsTruncatedAndTerminated) {
    char dest[16];
    std::memset(dest, 'X', sizeof(dest));

    std::string line = "GISTDG " + std::string(256, 'a');
    flexaids_copy_config_value(line.c_str(), dest, sizeof(dest));

    EXPECT_EQ(std::strlen(dest), sizeof(dest) - 1);
    EXPECT_EQ(dest[sizeof(dest) - 1], '\0');
}

TEST(BufferSafety, ConfigValueTrimsTrailingNewline) {
    char dest[32];
    flexaids_copy_config_value("GISTDN /tmp/rho.dx\n", dest, sizeof(dest));

    EXPECT_STREQ(dest, "/tmp/rho.dx");
}

TEST(BufferSafety, NullOrEmptyInputsStayTerminated) {
    char dest[8];
    std::memset(dest, 'X', sizeof(dest));

    flexaids_copy_config_value(nullptr, dest, sizeof(dest));
    EXPECT_EQ(dest[0], '\0');

    flexaids_copy_config_value("GISTDG", dest, sizeof(dest));
    EXPECT_EQ(dest[0], '\0');
}

TEST(BufferSafety, ReadCoorSkipsShortLines) {
    ReadCoorFixture fx;
    const std::string exact_53 =
        "ATOM    239  CB  ALA A  46      17.761  -3.260 -12.97";
    ASSERT_EQ(exact_53.size(), 53u);

    const std::string short_lines[] = {
        "",
        "ATOM  ",
        "ATOM    239  CB  ALA A  46",
        exact_53,
        exact_53 + "\n",
        exact_53 + "\r\n",
    };

    for (const auto& s : short_lines) {
        std::vector<char> buf(s.begin(), s.end());
        buf.push_back('\0');
        read_coor(&fx.FA, &fx.atoms, &fx.residue, buf.data(), fx.resnumold);
    }

    EXPECT_EQ(fx.FA.atm_cnt, 0);
    EXPECT_EQ(fx.FA.res_cnt, 0);
}

TEST(BufferSafety, ReadCoorSkipsMalformedNegativeAndBlankSerials) {
    ReadCoorFixture fx;
    const std::string bad_serials[] = {
        "abcde",
        "   -1",
        "-9999",
        "     ",
    };

    for (const auto& ser : bad_serials) {
        std::string line =
            "ATOM  " + ser + "  CA  ALA A  10       1.000   2.000   3.000  1.00 20.00           C\n";
        std::vector<char> buf(line.begin(), line.end());
        buf.push_back('\0');
        read_coor(&fx.FA, &fx.atoms, &fx.residue, buf.data(), fx.resnumold);
    }

    EXPECT_EQ(fx.FA.atm_cnt, 0);
    EXPECT_EQ(fx.FA.res_cnt, 0);
}

TEST(BufferSafety, ReadCoorAcceptsBoundarySerialsAndExact54CharLine) {
    ReadCoorFixture fx;

    // Exactly 54 chars, no trailing newline, serial = 0.
    std::string line0 = "ATOM      0  N   ALA A   1       1.250   2.500   3.750";
    ASSERT_EQ(line0.size(), 54u);
    std::vector<char> buf0(line0.begin(), line0.end());
    buf0.push_back('\0');
    read_coor(&fx.FA, &fx.atoms, &fx.residue, buf0.data(), fx.resnumold);

    // Serial = MAX_ATOM_NUMBER - 1 (99999).
    std::string line1 = "ATOM  99999  CA  ALA A   1      -4.000   5.000  -6.000  1.00 10.00           C\n";
    std::vector<char> buf1(line1.begin(), line1.end());
    buf1.push_back('\0');
    read_coor(&fx.FA, &fx.atoms, &fx.residue, buf1.data(), fx.resnumold);

    ASSERT_EQ(fx.FA.atm_cnt, 2);
    ASSERT_EQ(fx.FA.res_cnt, 1);
    EXPECT_EQ(fx.atoms[1].number, 0);
    EXPECT_EQ(fx.FA.num_atm[0], 1);
    EXPECT_FLOAT_EQ(fx.atoms[1].coor[0], 1.25f);
    EXPECT_FLOAT_EQ(fx.atoms[1].coor[1], 2.50f);
    EXPECT_FLOAT_EQ(fx.atoms[1].coor[2], 3.75f);

    EXPECT_EQ(fx.atoms[2].number, MAX_ATOM_NUMBER - 1);
    EXPECT_EQ(fx.FA.num_atm[MAX_ATOM_NUMBER - 1], 2);
    EXPECT_FLOAT_EQ(fx.atoms[2].coor[0], -4.0f);
    EXPECT_FLOAT_EQ(fx.atoms[2].coor[1], 5.0f);
    EXPECT_FLOAT_EQ(fx.atoms[2].coor[2], -6.0f);
}

TEST(BufferSafety, ReadCoorRejectsNullInputs) {
    ReadCoorFixture fx;
    char line[] = "ATOM      1  CA  ALA A   1       1.000   2.000   3.000\n";
    read_coor(nullptr, &fx.atoms, &fx.residue, line, fx.resnumold);
    read_coor(&fx.FA, &fx.atoms, &fx.residue, nullptr, fx.resnumold);
    EXPECT_EQ(fx.FA.atm_cnt, 0);

    int* saved_num_atm = fx.FA.num_atm;
    fx.FA.num_atm = nullptr;
    read_coor(&fx.FA, &fx.atoms, &fx.residue, line, fx.resnumold);
    fx.FA.num_atm = saved_num_atm;
    EXPECT_EQ(fx.FA.atm_cnt, 0);
}

TEST(BufferSafety, DirectInputPathTruncationIsDetected) {
    char buf[MAX_PATH__] = {};
    const std::string long_base(MAX_PATH__ - 1, 'd');

    const int emat_len = std::snprintf(buf, sizeof(buf), "%s/MC_st0r5.2_6.dat", long_base.c_str());
    EXPECT_GE(emat_len, static_cast<int>(sizeof(buf)));
    EXPECT_EQ(buf[sizeof(buf) - 1], '\0');

    const int deftyp_len = std::snprintf(buf, sizeof(buf), "%s/AMINO.def", long_base.c_str());
    EXPECT_GE(deftyp_len, static_cast<int>(sizeof(buf)));
    EXPECT_EQ(buf[sizeof(buf) - 1], '\0');

    const int sph_len = std::snprintf(buf, sizeof(buf), "%s/auto_cleft.sph", long_base.c_str());
    EXPECT_GE(sph_len, static_cast<int>(sizeof(buf)));
    EXPECT_EQ(buf[sizeof(buf) - 1], '\0');

    const std::string ok_base = "/tmp/flexaid";
    const int ok_len = std::snprintf(buf, sizeof(buf), "%s/AMINO.def", ok_base.c_str());
    EXPECT_GT(ok_len, 0);
    EXPECT_LT(ok_len, static_cast<int>(sizeof(buf)));
    EXPECT_STREQ(buf, "/tmp/flexaid/AMINO.def");
}

TEST(BufferSafety, BoundedKeywordScanAndSixCharConfigLine) {
    namespace fs = std::filesystem;
    const fs::path tmp_path = fs::temp_directory_path() / "flexaids_buffer_safety_input.inp";
    {
        std::ofstream out(tmp_path);
        ASSERT_TRUE(out.is_open());
        out << "PDBNAM\n";
        out << "RNGOPT\n";
        out << "METOPT" << std::string(128, 'Z') << " GA\n";
    }

    FILE* fp = std::fopen(tmp_path.string().c_str(), "r");
    ASSERT_NE(fp, nullptr);

    char buffer[MAX_PATH__ * 2] = {};
    int line_idx = 0;
    while (std::fgets(buffer, sizeof(buffer), fp)) {
        std::size_t blen = std::strlen(buffer);
        while (blen > 0 && (buffer[blen - 1] == '\n' || buffer[blen - 1] == '\r')) {
            buffer[--blen] = '\0';
        }
        char field[7] = {};
        if (blen >= 6) {
            std::memcpy(field, buffer, 6);
            field[6] = '\0';
        }
        if (line_idx == 0) {
            EXPECT_STREQ(field, "PDBNAM");
            EXPECT_LE(blen, 7u);
        } else if (line_idx == 1) {
            EXPECT_STREQ(field, "RNGOPT");
            EXPECT_LE(blen, 7u);
        } else if (line_idx == 2) {
            char a[7] = {};
            char val[3] = {};
            const int matched = std::sscanf(buffer, "%6s %2s", a, val);
            EXPECT_EQ(matched, 2);
            EXPECT_STREQ(a, "METOPT");
            EXPECT_EQ(std::strlen(a), 6u);
            EXPECT_STREQ(val, "ZZ");
        }
        ++line_idx;
    }
    std::fclose(fp);
    fs::remove(tmp_path);
    EXPECT_EQ(line_idx, 3);
}

TEST(BufferSafety, OneBasedProteinAtomSliceExcludesSentinelAndKeepsLastAtom) {
    constexpr int N = 4;
    atom atoms[N + 1] = {};
    atoms[0].number = -999;  // sentinel slot 0
    for (int i = 1; i <= N; ++i) {
        atoms[i].number = i * 10;
    }

    std::vector<atom> protein_atoms;
    protein_atoms.assign(atoms + 1, atoms + N + 1);

    ASSERT_EQ(protein_atoms.size(), static_cast<std::size_t>(N));
    EXPECT_EQ(protein_atoms.front().number, 10);
    EXPECT_EQ(protein_atoms.back().number, 40);
}
