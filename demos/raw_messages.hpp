// raw_messages.hpp - read a file of timestamped raw hex messages
//
// Accepts either 'timestamp,"hex",...' per line (the pyModeS sample CSV) or
// 'timestamp hex' per line. Shared by demo 6 and its investigation program.
#pragma once
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

struct RawLine {
    double t;          // receive time, seconds
    std::string hex;
};

inline std::vector<RawLine> read_raw_messages(const char* path) {
    std::ifstream in(path);
    if (!in) {
        std::printf("Cannot open %s\nDownload it from https://github.com/junzis/pyModeS/blob/master/"
                    "tests/data/sample_data_adsb.csv\n", path);
        std::exit(1);
    }
    std::vector<RawLine> out;
    std::string line;
    while (std::getline(in, line)) {
        for (char& c : line) if (c == ',' || c == '"') c = ' ';
        std::istringstream ss(line);
        RawLine l;
        if (ss >> l.t >> l.hex) out.push_back(l);
    }
    return out;
}

// The pyModeS sample has whole-second timestamps, so several messages share one.
// Spread the messages within each second evenly over that second (the receiver
// got them in file order), which is the usual workaround.
inline void spread_within_seconds(std::vector<RawLine>& lines) {
    for (size_t i = 0; i < lines.size();) {
        size_t j = i;
        while (j < lines.size() && lines[j].t == lines[i].t) ++j;
        for (size_t k = i; k < j; ++k) lines[k].t += (k - i + 0.5) / double(j - i);
        i = j;
    }
}
