#include "decode.hpp"
#include <algorithm>
#include <cmath>

static constexpr double PI = 3.14159265358979323846;

static uint32_t bits(const Msg& m, int start, int len) {
    uint32_t v = 0;
    for (int i = start - 1; i < start - 1 + len; ++i)
        v = (v << 1) | ((m[i / 8] >> (7 - i % 8)) & 1);
    return v;
}
// ME field starts at message bit 33
static uint32_t me(const Msg& m, int start, int len){
    return bits(m, 32 + start, len); 
}

uint32_t compute_crc(const Msg& m) {
    uint32_t crc = 0;
    for (int i = 0; i < 11; ++i) {
        crc ^= uint32_t(m[i]) << 16;
        for (int b = 0; b < 8; ++b) {
            crc <<= 1;
            if (crc & 0x1000000) crc ^= 0x1FFF409;
        }
    }
    return crc & 0xFFFFFF;
}

bool crc_ok(const Msg& m) {
    uint32_t parity = (m[11] << 16) | (m[12] << 8) | m[13];
    return compute_crc(m) == parity;
}
int get_df(const Msg& m){ 
    return m[0] >> 3; 
}
int get_ca(const Msg& m){ 
    return m[0] & 0x07;
}
int get_tc(const Msg& m){ 
    return m[4] >> 3;
}
uint32_t get_icao(const Msg& m){ 
    return (m[1] << 16) | (m[2] << 8) | m[3];
}

static bool is_adsb(const Msg& m) {
    int df = get_df(m);
    return df == 17 || df == 18;
}

std::optional<std::string> get_callsign(const Msg& m) {
    if (!is_adsb(m)) return std::nullopt;
    int tc = get_tc(m);
    if (tc < 1 || tc > 4) return std::nullopt;

    static const char* charset =
        "#ABCDEFGHIJKLMNOPQRSTUVWXYZ#####"
        " ###############0123456789######";

    std::string cs;
    for (int i = 0; i < 8; ++i)
        cs += charset[me(m, 9 + i * 6, 6)];

    while (!cs.empty() && (cs.back() == ' ' || cs.back() == '#')) cs.pop_back();
    return cs;
}

std::optional<int> get_altitude(const Msg& m) {
    if (!is_adsb(m)) return std::nullopt;
    int tc = get_tc(m);
    if (tc < 9 || tc > 18) return std::nullopt;   // TC 20-22 = GNSS alt, different encoding

    uint32_t alt = me(m, 9, 12);
    bool q = (alt >> 4) & 1;
    if (!q) return std::nullopt;  // Gillham (100 ft) code, rare, not handled

    uint32_t n = ((alt >> 5) << 4) | (alt & 0x0F); // remove Q bit
    return int(n) * 25 - 1000;
}


std::optional<Velocity> get_velocity(const Msg& m) {
    if (!is_adsb(m)) return std::nullopt;
    if (get_tc(m) != 19) return std::nullopt;

    int st = me(m, 6, 3);
    if (st < 1 || st > 4) return std::nullopt;

    Velocity v{};
    int mult = (st == 2 || st == 4) ? 4 : 1;

    if (st == 1 || st == 2) {
        int dew = me(m, 14, 1), vew = me(m, 15, 10);
        int dns = me(m, 25, 1), vns = me(m, 26, 10);
        if (vew == 0 || vns == 0) return std::nullopt; // not available

        double vx = (vew - 1) * mult * (dew ? -1 : 1);
        double vy = (vns - 1) * mult * (dns ? -1 : 1);

        v.speed_kt  = std::hypot(vx, vy);
        v.angle_deg = std::fmod(std::atan2(vx, vy) * 180.0 /PI  + 360.0, 360.0);
        v.angle_valid = true;
        v.is_airspeed = false;
    } else {
        int hdg_ok = me(m, 14, 1);
        int hdg    = me(m, 15, 10);
        int as_typ = me(m, 25, 1);
        int as     = me(m, 26, 10);
        if (as == 0) return std::nullopt;

        v.speed_kt    = (as - 1) * mult;
        v.angle_valid = hdg_ok;
        v.angle_deg   = hdg * 360.0 / 1024.0;
        v.is_airspeed = true;
        v.is_tas      = as_typ;
    }

    int vr_sign = me(m, 37, 1);
    int vr      = me(m, 38, 9);
    if (vr != 0){
        v.vrate_fpm = (vr - 1) * 64 * (vr_sign ? -1 : 1);
    }

    return v;
}


std::optional<OperationalStatus> get_operational_status(const Msg& m) {
    if (!is_adsb(m) || get_tc(m) != 31) return std::nullopt;
    OperationalStatus s;
    s.subtype    = me(m, 6, 3);
    s.version    = me(m, 41, 3);
    s.nic_supp_a = me(m, 44, 1);
    s.nacp       = me(m, 45, 4);
    return s;
}

std::optional<double> nacp_to_metres(int nacp) {
    // DO-260B: 95% accuracy bound (EPU) for each NACp category
    static const double bound[12] = {0, 18520, 7408, 3704, 1852, 926, 555.6, 185.2, 92.6, 30, 10, 3};
    if (nacp < 1 || nacp > 11) return std::nullopt;
    return bound[nacp];
}

std::optional<int> get_velocity_accuracy(const Msg& m) {
    if (!is_adsb(m) || get_tc(m) != 19) return std::nullopt;
    return int(me(m, 11, 3));
}

// ---------------------------------------------------------------------------
// Position (CPR = Compact Position Reporting)
//
// Latitude and longitude are each sent as a 17-bit fraction of a "zone".
// Even frames divide the globe into 60 latitude zones, odd frames into 59.
// One frame alone is ambiguous (which zone?); an even + odd pair is not.
// ---------------------------------------------------------------------------

static constexpr double CPR_SCALE = 131072.0;  // 2^17

// Mathematical modulo: result is always in [0, n), even for negative x
static double cpr_mod(double x, double n) {
    return x - n * std::floor(x / n);
}

int cpr_nl(double lat_deg) {
    double lat = std::fabs(lat_deg);
    if (lat == 0.0)  return 59;
    if (lat == 87.0) return 2;
    if (lat > 87.0)  return 1;

    const double nz = 15.0;  // number of latitude zones between equator and pole
    double a = 1.0 - std::cos(PI / (2.0 * nz));
    double b = std::pow(std::cos(PI / 180.0 * lat), 2);
    return int(std::floor(2.0 * PI / std::acos(1.0 - a / b)));
}

static bool is_airborne_position(const Msg& m) {
    if (!is_adsb(m)) return false;
    int tc = get_tc(m);
    return (tc >= 9 && tc <= 18) || (tc >= 20 && tc <= 22);
}

std::optional<CprFormat> get_cpr_format(const Msg& m) {
    if (!is_airborne_position(m)) return std::nullopt;
    return me(m, 22, 1) == 0 ? CprFormat::Even : CprFormat::Odd;
}

std::optional<Position> get_position(const Msg& even, const Msg& odd, bool odd_is_newer) {
    // 1. Sanity checks: right message type, right format bit, same aircraft
    if (!is_airborne_position(even) || !is_airborne_position(odd)) return std::nullopt;
    if (me(even, 22, 1) != 0 || me(odd, 22, 1) != 1) return std::nullopt;
    if (get_icao(even) != get_icao(odd)) return std::nullopt;

    // 2. Raw CPR values as fractions in [0, 1)
    double lat_cpr_even = me(even, 23, 17) / CPR_SCALE;
    double lon_cpr_even = me(even, 40, 17) / CPR_SCALE;
    double lat_cpr_odd  = me(odd,  23, 17) / CPR_SCALE;
    double lon_cpr_odd  = me(odd,  40, 17) / CPR_SCALE;

    // 3. Latitude: find the zone index j, then the latitude in each frame
    const double dlat_even = 360.0 / 60.0;
    const double dlat_odd  = 360.0 / 59.0;

    double j = std::floor(59.0 * lat_cpr_even - 60.0 * lat_cpr_odd + 0.5);

    double lat_even = dlat_even * (cpr_mod(j, 60.0) + lat_cpr_even);
    double lat_odd  = dlat_odd  * (cpr_mod(j, 59.0) + lat_cpr_odd);

    // Results come out in [0, 360); southern hemisphere is 270-360
    if (lat_even >= 270.0) lat_even -= 360.0;
    if (lat_odd  >= 270.0) lat_odd  -= 360.0;

    // If the two latitudes fall in different longitude-zone bands the pair
    // can't be combined (the aircraft crossed a boundary between frames)
    if (cpr_nl(lat_even) != cpr_nl(lat_odd)) return std::nullopt;

    // 4. Longitude: uses the latitude of the newer frame
    double lat = odd_is_newer ? lat_odd     : lat_even;
    double lon_cpr = odd_is_newer ? lon_cpr_odd : lon_cpr_even;

    int nl    = cpr_nl(lat);
    int zones = std::max(odd_is_newer ? nl - 1 : nl, 1);   // number of lon zones in the newer frame
    double dlon = 360.0 / zones;

    double m = std::floor(lon_cpr_even * (nl - 1) - lon_cpr_odd * nl + 0.5);
    double lon = dlon * (cpr_mod(m, zones) + lon_cpr);

    if (lon >= 180.0) lon -= 360.0;   // convert [0, 360) to [-180, 180)

    return Position{lat, lon};
}