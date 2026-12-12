// GENERATED -- DO NOT EDIT, run scripts/gen_dataset_codes.py
//
// Every PDB code list the engine executes, generated from ONE declared canonical
// source per dataset. Hand-editing this file is what the generator exists to stop:
// scripts/gen_dataset_codes.py --check regenerates and diffs, and fails with both
// sha256 values if the committed file disagrees with its source.
//
// Sources (path, sha256 of the source AT GENERATION TIME, provenance):
//   astex_diverse  benchmarks/astex_diverse/astex_diverse_set.csv
//                  sha256=a6384bdda9ba5a73d58284149287f584452805b549b0ea665be944f6e6497708
//                  n=85 provenance=ROSTER_CSV primary_source=10.1021/jm061277y
//   hap2           benchmarks/datasets/hap2.yaml
//                  sha256=8dcf34e6a025093587d066dd8ecc110bcf02d7d48df7ef05b329d8b4f52cbda1
//                  n=59 provenance=DEFINITION_YAML primary_source=10.1021/acs.jcim.5b00078
//   casf2016       benchmarks/datasets/casf2016_core_codes.csv
//                  sha256=59b89437bf73dfe0cd32a8ae86e6822a73188f51c5e355feea0f09b139a0d917
//                  n=285 provenance=ROSTER_CSV primary_source=10.1021/acs.jcim.8b00545
//
// provenance=EXTRACTED_FROM_CODE means the source was lifted out of the C++ literal
// because no definition file held the list. That is CIRCULAR: it proves only what
// the code already said. scripts/check_dataset_identity.py reports it UNVERIFIED.
// =============================================================================

#ifndef FLEXAIDDS_GENERATED_DATASET_CODES_INC
#define FLEXAIDDS_GENERATED_DATASET_CODES_INC

#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

namespace flexaids {
namespace generated {

// astex_diverse -- benchmarks/astex_diverse/astex_diverse_set.csv (ROSTER_CSV)
inline const std::vector<std::string>& astex_diverse_codes() {
    static const std::vector<std::string> v = {
        "1G9V", "1GM8", "1GPK", "1HNN", "1HP0", "1HQ2", "1IA1", "1IGJ",
        "1J3J", "1JD0", "1JJE", "1K3U", "1KE5", "1KZK", "1L2S", "1L7F",
        "1LPZ", "1M2Z", "1MEH", "1MQ6", "1N1M", "1N2J", "1N2V", "1N46",
        "1NAV", "1OF1", "1OF6", "1OPK", "1OQ5", "1OWE", "1P2Y", "1P62",
        "1PMN", "1Q1G", "1Q41", "1Q4G", "1R1H", "1R55", "1R58", "1R9O",
        "1S19", "1S3V", "1SG0", "1SJ0", "1SQ5", "1T40", "1T46", "1T9B",
        "1TT1", "1TW6", "1TZ8", "1U1C", "1U4D", "1UML", "1UNL", "1UOU",
        "1V0P", "1V48", "1V4S", "1VCJ", "1W1P", "1W2G", "1X8X", "1XM6",
        "1XOZ", "1Y6B", "1Y6R", "1YGC", "1YQY", "1YV3", "1YVF", "1YWR",
        "1Z95", "2BM2", "2BR1", "2BSM", "2BYS", "2C3I", "2CET", "2CGR",
        "2D3U", "2GBP", "2HB1", "2HR7", "2J62",
    };
    return v;
}

// hap2 -- benchmarks/datasets/hap2.yaml (DEFINITION_YAML)
inline const std::vector<std::string>& hap2_codes() {
    static const std::vector<std::string> v = {
        "1A28", "1A4Q", "1A9M", "1ADB", "1AI5", "1B6M", "1B9V", "1BMA",
        "1C1B", "1C5C", "1C83", "1CBX", "1CIL", "1D3H", "1D4P", "1DBB",
        "1DWD", "1EBY", "1EED", "1ETA", "1ETR", "1F0R", "1F0S", "1FCX",
        "1FEN", "1FKI", "1FL3", "1FPC", "1GKC", "1HPV", "1HTF", "1HWI",
        "1IDA", "1IGJ", "1IMB", "1IVC", "1K1J", "1KZK", "1LAM", "1LPM",
        "1MEH", "1MLD", "1MMV", "1MRK", "1MTS", "1N2V", "1OKL", "1OPK",
        "1OWE", "1PHD", "1POC", "1QPJ", "1RBP", "1STP", "1TLP", "1TMN",
        "1TNI", "1ULB", "1UNL",
    };
    return v;
}

// casf2016 -- benchmarks/datasets/casf2016_core_codes.csv (ROSTER_CSV)
inline const std::vector<std::string>& casf2016_codes() {
    static const std::vector<std::string> v = {
        "3UI7", "3UUO", "4LLX", "5C28", "5C2H", "2V00", "3PRS", "3PWW",
        "3URI", "3WZ8", "3QGY", "4M0Y", "4M0Z", "4QD6", "4RFM", "4CR9",
        "4CRA", "4CRC", "4TY7", "4X6P", "4AGN", "4AGP", "4AGQ", "5A7B",
        "5ABA", "2C3I", "3BGZ", "3JYA", "4K18", "5DWR", "2V7A", "3K5V",
        "3MSS", "3PYY", "4TWP", "3U8K", "3U8N", "3WTJ", "3ZDG", "4QAC",
        "1A30", "1EBY", "1G2K", "2QNQ", "3O9I", "3P5O", "3U5J", "4LZS",
        "4OGJ", "4WIV", "1PS3", "3D4Z", "3DX1", "3DX2", "3EJR", "3EBP",
        "3G2N", "3L7B", "3SYR", "4EKY", "2VVN", "2W4X", "2W66", "2WCA",
        "2XJ7", "3ARP", "3ARQ", "3ARU", "3ARV", "3ARY", "3CJ4", "3GNW",
        "4EO8", "4IH5", "4IH7", "1E66", "1GPK", "1GPN", "1H22", "1H23",
        "3F3A", "3F3C", "3F3D", "3F3E", "4MME", "2CBV", "2CET", "2J78",
        "2J7H", "2WBG", "2VKM", "3RSX", "3UDH", "4DJV", "4GID", "2WVT",
        "2XII", "4J28", "4JFS", "4PCS", "1R5Y", "1S38", "3GC5", "3GE7",
        "3RR4", "2ZB1", "3E92", "3E93", "4DLI", "4F9W", "3QQS", "3R88",
        "3TWP", "4GKM", "4OWM", "2R9W", "3GR2", "3GV9", "4JXS", "4KZ6",
        "1BZC", "2HB1", "2QBP", "2QBQ", "2QBR", "1Q8T", "1Q8U", "1YDR",
        "1YDT", "3AG9", "1QF1", "1Z9G", "3FCQ", "4TMN", "5TMN", "3COY",
        "3COZ", "3IVG", "4DDH", "4DDK", "1PXN", "2FVD", "2XNB", "3PXF",
        "4EOR", "4E5W", "4IVB", "4IVC", "4IVD", "4K77", "4E6Q", "4F09",
        "4GFM", "4HGE", "4JIA", "1NVQ", "2BR1", "2BRB", "3JVR", "3JVS",
        "2ZCQ", "2ZCR", "2ZY1", "3ACW", "4EA2", "1BCU", "1OYT", "2ZDA",
        "3BV9", "3UTU", "2P4Y", "2YFE", "3B1M", "3FUR", "3U9Q", "2WTV",
        "3E5A", "3MYG", "3UO4", "3UP2", "1C5Z", "1O5B", "1OWH", "1SQA",
        "3KGP", "2WEG", "3DD0", "3KWA", "3RYJ", "4JSZ", "1YC1", "2XDL",
        "2YKI", "3B27", "3RLR", "1Z95", "3B5R", "3B65", "3B68", "3G0W",
        "1P1N", "1P1Q", "1SYI", "2AL5", "4U4S", "3G2Z", "3G31", "4DE1",
        "4DE2", "4DE3", "1VSO", "3FV1", "3FV2", "3GBB", "4DLD", "1QKT",
        "2P15", "2POG", "2QE4", "4MGD", "1LPG", "1MQ6", "1Z6E", "2XBV",
        "2Y5H", "1NC1", "1NC3", "1Y6R", "4F2W", "4F3C", "1K1I", "1O3F",
        "1UTO", "3GY4", "4ABG", "2FXS", "2IWX", "2VW5", "2WER", "2YGE",
        "3KR8", "4J21", "4J3L", "4KZQ", "4KZU", "2WN9", "2WNC", "2X00",
        "2XYS", "2YMD", "3NW9", "3OE4", "3OE5", "3OZS", "3OZT", "3AO4",
        "3ZSO", "3ZSX", "3ZT2", "4CIG", "2XB8", "3N76", "3N7A", "3N86",
        "4CIW", "4BKT", "4W9C", "4W9H", "4W9I", "4W9L", "3NQ9", "3UEU",
        "3UEV", "3UEW", "3UEX", "3EHY", "3LKA", "3NX7", "3TSK", "4GR0",
        "1O0H", "1U1B", "1W4O", "3D6Q", "3DXG",
    };
    return v;
}

/// What a generated list claims to implement: the canonical source it was read
/// from, that source's sha256 at generation time, and how trustworthy the
/// provenance is. Recorded into RUN_RECEIPT.json so a run's executed roster can
/// be checked against its declared source instead of taken on faith.
struct DatasetCodeSource {
    const char* slug;
    const char* cpp_function;
    const char* source_path;
    const char* source_sha256;
    const char* provenance;
    const char* primary_source;
    std::size_t count;
};

inline const std::vector<DatasetCodeSource>& dataset_code_sources() {
    static const std::vector<DatasetCodeSource> v = {
        {"astex_diverse", "DatasetRunner::astex_diverse_codes",
         "benchmarks/astex_diverse/astex_diverse_set.csv",
         "a6384bdda9ba5a73d58284149287f584452805b549b0ea665be944f6e6497708",
         "ROSTER_CSV", "10.1021/jm061277y", 85},
        {"hap2", "DatasetRunner::hap2_codes",
         "benchmarks/datasets/hap2.yaml",
         "8dcf34e6a025093587d066dd8ecc110bcf02d7d48df7ef05b329d8b4f52cbda1",
         "DEFINITION_YAML", "10.1021/acs.jcim.5b00078", 59},
        {"casf2016", "DatasetRunner::casf2016_codes",
         "benchmarks/datasets/casf2016_core_codes.csv",
         "59b89437bf73dfe0cd32a8ae86e6822a73188f51c5e355feea0f09b139a0d917",
         "ROSTER_CSV", "10.1021/acs.jcim.8b00545", 285},
    };
    return v;
}

/// Codes for a dataset slug. THROWS on an unknown slug: an engine that cannot
/// name the declaration it is executing must not execute a list at all.
inline const std::vector<std::string>& dataset_codes(const std::string& slug) {
    if (slug == "astex_diverse") return astex_diverse_codes();
    if (slug == "hap2") return hap2_codes();
    if (slug == "casf2016") return casf2016_codes();
    throw std::runtime_error("dataset_codes: no generated code list declared for slug '"
                             + slug + "' (see scripts/gen_dataset_codes.py REGISTRY)");
}

/// Source record for a dataset slug. THROWS on an unknown slug, same rationale.
inline const DatasetCodeSource& dataset_code_source(const std::string& slug) {
    for (const auto& s : dataset_code_sources()) {
        if (slug == s.slug) return s;
    }
    throw std::runtime_error("dataset_code_source: no generated code list declared for "
                             "slug '" + slug + "'");
}

}  // namespace generated
}  // namespace flexaids

#endif  // FLEXAIDDS_GENERATED_DATASET_CODES_INC
