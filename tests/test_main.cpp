// test_main.cpp - proves the decoder works on real ADS-B messages
//
// Every test is a row in a table: a real message (from "The 1090 MHz Riddle",
// mode-s.org), the aircraft it came from, and what it should decode to.
// To add a test, add a row.
#include "decode.hpp"
#include "hex.hpp"
#include "position_decode_pair.hpp"

#include <cmath>
#include <cstdio>
#include <optional>
#include <string>

static int g_pass = 0;
static int g_fail = 0;

static void check(bool ok, const char* what, const char* hex) {
    if (ok) { ++g_pass; return; }
    ++g_fail;
    std::printf("FAIL  %-28s  %s\n", hex, what);
}

static bool near(double a, double b, double tol) { return std::fabs(a - b) <= tol; }

// ---------------------------------------------------------------------------
// 1. Single messages: header fields + decoded values
// ---------------------------------------------------------------------------
struct MessageTest {
    const char* hex;
    uint32_t icao;
    int tc;
    const char* callsign;              // nullptr = not an identification message
    std::optional<int> altitude_ft;
    std::optional<double> speed_kt;
    std::optional<double> angle_deg;
    std::optional<int> vrate_fpm;
};

static const MessageTest MESSAGES[] = {
    // hex                             ICAO      TC  callsign   alt     speed   angle   vrate
    {"8D4840D6202CC371C32CE0576098", 0x4840D6,  4, "KLM1023", {},     {},     {},     {}},
    {"8D406B902015A678D4D220AA4BDA", 0x406B90,  4, "EZY85MH", {},     {},     {},     {}},
    {"8D40621D58C382D690C8AC2863A7", 0x40621D, 11, nullptr,   38000,  {},     {},     {}},
    {"8D40621D58C386435CC412692AD6", 0x40621D, 11, nullptr,   38000,  {},     {},     {}},
    {"8D485020994409940838175B284F", 0x485020, 19, nullptr,   {},     159.20, 182.88, -832},   // ground speed
    {"8DA05F219B06B6AF189400CBC33F", 0xA05F21, 19, nullptr,   {},     375.0,  243.98, -2304},  // airspeed
};


static void run_message_tests() {
    for (const MessageTest& t : MESSAGES) {
        auto m = parse_hex(t.hex);
        check(m.has_value(), "parses as hex", t.hex);
        if (!m) continue;

        check(crc_ok(*m),               "CRC ok",   t.hex);
        check(get_df(*m) == 17,         "DF = 17",  t.hex);
        check(get_icao(*m) == t.icao,   "ICAO",     t.hex);
        check(get_tc(*m) == t.tc,       "type code", t.hex);

        auto cs = get_callsign(*m);
        if (t.callsign) check(cs && *cs == t.callsign, "callsign", t.hex);
        else            check(!cs, "no callsign", t.hex);

        auto alt = get_altitude(*m);
        if (t.altitude_ft) check(alt && *alt == *t.altitude_ft, "altitude", t.hex);
        else               check(!alt, "no altitude", t.hex);

        auto v = get_velocity(*m);
        if (t.speed_kt) {
            check(v && near(v->speed_kt, *t.speed_kt, 0.01),   "speed", t.hex);
            check(v && near(v->angle_deg, *t.angle_deg, 0.01), "track/heading", t.hex);
            check(v && v->vrate_fpm == t.vrate_fpm,            "vertical rate", t.hex);
        } else {
            check(!v, "no velocity", t.hex);
        }
    }
}

// ---------------------------------------------------------------------------
// 2. Positions: an even + odd frame pair from the same aircraft
// ---------------------------------------------------------------------------
struct PositionTest {
    const char* even;
    const char* odd;
    bool odd_is_newer;
    double lat, lon;
};

static const PositionTest POSITIONS[] = {
    // 40621D at 38000 ft over the Netherlands
    {"8D40621D58C382D690C8AC2863A7", "8D40621D58C386435CC412692AD6", false, 52.25720, 3.91937},
    {"8D40621D58C382D690C8AC2863A7", "8D40621D58C386435CC412692AD6", true,  52.26578, 3.93891},
};

static void run_position_tests() {
    for (const PositionTest& t : POSITIONS) {
        auto p = get_position(*parse_hex(t.even), *parse_hex(t.odd), t.odd_is_newer);
        check(p && near(p->lat_deg, t.lat, 1e-5), "latitude",  t.even);
        check(p && near(p->lon_deg, t.lon, 1e-5), "longitude", t.even);
    }

    // The pair decoder must find the same answer from a stream of messages,
    // ignore other aircraft, and refuse frames more than 10 s apart.
    const char* E = POSITIONS[0].even;
    const char* O = POSITIONS[0].odd;
    const char* OTHER = "8D4840D6202CC371C32CE0576098";

    PositionPairDecoder d;
    check(!d.add(*parse_hex(E), 0.0),     "first frame alone gives no position", E);
    check(!d.add(*parse_hex(OTHER), 0.5), "other aircraft ignored", OTHER);
    auto p = d.add(*parse_hex(O), 1.0);
    check(p && near(p->lat_deg, 52.26578, 1e-5), "stream: odd completes pair", O);
    check(!d.add(*parse_hex(E), 20.0),    "frames 19 s apart rejected", E);
}

// ---------------------------------------------------------------------------
// 3. Bad input must be rejected
// ---------------------------------------------------------------------------
static void run_rejection_tests() {
    // Not 28 hex characters
    for (const char* hex : {"", "8D4840D6202CC371", "8D4840D6202CC371C32CE05760ZZ",
                            "8D4840D6202CC371C32CE05760988"})
        check(!parse_hex(hex), "rejected as bad hex", hex);

    // Valid hex, but corrupted: CRC must fail
    const char* corrupted = "8D4840D6202CC371C32CE0576099";
    check(!crc_ok(*parse_hex(corrupted)), "corrupted message fails CRC", corrupted);

    // Not ADS-B (DF11): decoders return nothing
    const char* df11 = "5D4840D6202CC371C32CE0576098";
    auto m = *parse_hex(df11);
    check(get_df(m) == 11 && !get_callsign(m), "non-ADS-B not decoded", df11);
}

// ---------------------------------------------------------------------------
// 4. Operational status (TC 31). No real TC 31 vector is available, so this one
//    is built from the field layout used by pyModeS's own (synthetic) tests:
//    version 2, NIC supplement A 1, NACp 10, SIL 3, NIC baro 1.
// ---------------------------------------------------------------------------
static void run_operational_status_tests() {
    uint64_t me_field = (uint64_t(31) << 51) | (uint64_t(2) << 13) | (uint64_t(1) << 12) |
                        (uint64_t(10) << 8) | (uint64_t(3) << 4) | (uint64_t(1) << 3);
    Msg m{};
    m[0] = 0x8D; m[1] = 0x40; m[2] = 0x00; m[3] = 0x00;
    for (int i = 0; i < 7; ++i) m[4 + i] = uint8_t(me_field >> (8 * (6 - i)));
    uint32_t crc = compute_crc(m);
    m[11] = uint8_t(crc >> 16); m[12] = uint8_t(crc >> 8); m[13] = uint8_t(crc);

    const char* what = "synthetic TC 31";
    check(crc_ok(m) && get_tc(m) == 31, "TC 31 message is valid", what);
    auto s = get_operational_status(m);
    check(s && s->subtype == 0 && s->version == 2, "TC 31 subtype and version", what);
    check(s && s->nic_supp_a == 1 && s->nacp == 10, "TC 31 NIC supplement A and NACp", what);
    check(nacp_to_metres(10) == 10.0 && nacp_to_metres(9) == 30.0 && !nacp_to_metres(0),
          "NACp to metres", what);
    check(!get_operational_status(*parse_hex("8D4840D6202CC371C32CE0576098")), "TC 4 is not TC 31", what);
}

int main() {
    run_message_tests();
    run_position_tests();
    run_rejection_tests();
    run_operational_status_tests();

    std::printf("%d passed, %d failed\n", g_pass, g_fail);
    return g_fail ? 1 : 0;
}
