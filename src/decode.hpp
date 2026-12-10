#pragma once
#include <array>
#include <cstdint>
#include <optional>
#include <string>

using Msg = std::array<uint8_t, 14>;

struct Velocity {
    double speed_kt;
    double angle_deg;       // track if ground speed, heading if airspeed
    bool is_airspeed;     // false = ground speed (ST 1/2), true = airspeed (ST 3/4)
    bool is_tas;          // only meaningful if is_airspeed
    bool angle_valid;
    std::optional<int> vrate_fpm;
};

struct Position {
    double lat_deg;
    double lon_deg;
};

enum class CprFormat { Even, Odd };

// CRC of the first 88 bits (what the last 24 bits should contain)
uint32_t compute_crc(const Msg& msg);
bool crc_ok(const Msg& msg);

int get_df(const Msg& msg);
int get_ca(const Msg& msg);
int get_tc(const Msg& msg);
uint32_t get_icao(const Msg& msg);


std::optional<std::string> get_callsign(const Msg& msg);  // TC 1-4
std::optional<int> get_altitude(const Msg& msg);  // TC 9-18, feet
std::optional<Velocity> get_velocity(const Msg& msg);  // TC 19

// Operational status (TC 31): carries the position accuracy category NACp.
// Version 0 transponders don't send NACp (the field is then meaningless).
struct OperationalStatus {
    int subtype;      // 0 = airborne, 1 = surface
    int version;      // ADS-B version 0, 1 or 2
    int nic_supp_a;
    int nacp;         // navigation accuracy category, position (0 = unknown, 11 = best)
};
std::optional<OperationalStatus> get_operational_status(const Msg& msg);  // TC 31

// NACp -> 95% horizontal position accuracy bound in metres (nullopt for 0 = unknown)
std::optional<double> nacp_to_metres(int nacp);

// Velocity accuracy field of a TC 19 message (NACv in v1/v2, NUCr in v0), 0-7
std::optional<int> get_velocity_accuracy(const Msg& msg);

// Airborne position (TC 9-18, 20-22) from one even and one odd CPR frame of
// the same aircraft (globally unambiguous decoding). The position returned is
// the one in the newer frame, so tell it which frame arrived last.
// Returns nullopt if the frames are the wrong type/format, come from different
// aircraft, or straddle a longitude-zone boundary (wait for a fresh pair).
std::optional<Position> get_position(const Msg& even, const Msg& odd, bool odd_is_newer);

// Even or odd CPR frame? nullopt if the message isn't an airborne position.
std::optional<CprFormat> get_cpr_format(const Msg& msg);

// Number of longitude zones at a given latitude (the CPR "NL" function, 1-59).
// Exposed because tests and the future CPR encoder/simulator need it.
int cpr_nl(double lat_deg);