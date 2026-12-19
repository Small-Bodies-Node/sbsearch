#include <algorithm>
#include <iostream>
#include <limits>
#include <regex>
#include <sstream>
#include <string>
#include <string_view>
#include <boost/json.hpp>

#include "sbsearch/exceptions.h"
#include "sbsearch/json.h"
#include "sbsearch/orbital_elements.h"
#include "sbsearch/util/string.h"

#define FLOAT_PATTERN R"((?:\d*\.\d\d*|\d+)(?:[eE][+-]?\d+)?)"

using sbsearch::json::get_string_as_long_double;
using sbsearch::json::get_string_as_optional_long_double;
using std::string;
using std::string_view;

namespace sbsearch
{
    bool OrbitalElements::is_complete() const
    {
        // Need one of {TP, QR}, {MA, A} or {MA, N}
        if (Tp.has_value() && qr.has_value())
            return true;
        if (ma.has_value() && a.has_value())
            return true;
        if (ma.has_value() && n.has_value())
            return true;
        return false;
    }

    bool operator==(const OrbitalElements &a, const OrbitalElements &b)
    {
        return (a.epoch == b.epoch) &&
               (a.ec == b.ec) &&
               (a.qr == b.qr) &&
               (a.Tp == b.Tp) &&
               (a.om == b.om) &&
               (a.w == b.w) &&
               (a.in == b.in) &&
               (a.ma == b.ma) &&
               (a.a == b.a) &&
               (a.n == b.n);
    }

    bool operator!=(const OrbitalElements &a, const OrbitalElements &b)
    {
        return !(a == b);
    }

    std::ostream &operator<<(std::ostream &os, const OrbitalElements &orbit)
    {
        auto value_or_null = [&os](optional<long double> value)
        {
            if (value)
                os << *value;
            else
                os << "null";
        };

        constexpr auto precision{std::numeric_limits<long double>::digits10 + 1};
        os << std::setprecision(precision)
           << "EPOCH=" << orbit.epoch
           << "\n"
           << "EC=" << orbit.ec
           << " QR=";
        value_or_null(orbit.qr);
        os << " TP=";
        value_or_null(orbit.Tp);
        os << "\n"
           << "OM=" << orbit.om
           << " W=" << orbit.w
           << " IN=" << orbit.in
           << "\n"
           << "MA=";
        value_or_null(orbit.ma);
        os << " A=";
        value_or_null(orbit.a);
        os << " N=";
        value_or_null(orbit.n);
        return os;
    }

    std::istream &operator>>(std::istream &is, OrbitalElements &orbit)
    {
        std::regex pattern{R"/((\w+)\s*=\s*()/" FLOAT_PATTERN "|null)"};
        for (string line; getline(is, line);)
        {
            if (line.size() == 0 || line[0] == '#')
                continue;

            auto start = std::sregex_iterator(line.begin(), line.end(), pattern);
            auto end = std::sregex_iterator();
            for (std::sregex_iterator i = start; i != end; i++)
            {
                std::smatch matches = *i;
                string key = matches[1].str();
                std::transform(key.begin(), key.end(), key.begin(),
                               [](unsigned char c)
                               { return std::tolower(c); });

                optional<long double> value;
                if (matches[2].str() != "null")
                    value = std::stold(matches[2].str());

                if (key == "epoch")
                    orbit.epoch = *value;
                else if ((key == "ec") || (key == "e"))
                    orbit.ec = *value;
                else if ((key == "qr") || (key == "q"))
                    orbit.qr = value;
                else if (key == "tp")
                    orbit.Tp = value;
                else if ((key == "om") || (key == "node"))
                    orbit.om = *value;
                else if ((key == "w") || (key == "peri"))
                    orbit.w = *value;
                else if ((key == "in") || (key == "i"))
                    orbit.in = *value;
                else if ((key == "ma") || (key == "m"))
                    orbit.ma = value;
                else if (key == "a")
                    orbit.a = value;
                else if (key == "n")
                    orbit.n = value;
                else
                    throw OrbitError("invalid orbit parameter input \"" + line + '"');
            }
        }
        return is;
    }
}

namespace boost::json
{
    void tag_invoke(const value_from_tag &, value &jv, const sbsearch::OrbitalElements &orbit)
    {
        auto to_optional_string_value = [](optional<long double> x)
        {
            return value_from(x.has_value()
                                  ? std::make_optional(std::to_string(*x))
                                  : std::nullopt);
        };

        jv = {
            {"description", "Heliocentric ecliptic elements in J2000 reference frame, IAU76/80 obliquity.  Angles in degrees, distances in au, rates as per day, dates in TDB."},
            {"epoch", std::to_string(orbit.epoch)},
            {"ec", std::to_string(orbit.ec)},
            {"qr", to_optional_string_value(orbit.qr)},
            {"Tp", to_optional_string_value(orbit.Tp)},
            {"om", std::to_string(orbit.om)},
            {"w", std::to_string(orbit.w)},
            {"in", std::to_string(orbit.in)},
            {"ma", to_optional_string_value(orbit.ma)},
            {"a", to_optional_string_value(orbit.a)},
            {"n", to_optional_string_value(orbit.n)},
        };
    }

    sbsearch::OrbitalElements tag_invoke(const value_to_tag<sbsearch::OrbitalElements> &, const value &jv)
    {
        using sbsearch::json::get_string_as_long_double;
        using sbsearch::json::get_string_as_optional_long_double;

        object obj = jv.as_object();
        return {
            get_string_as_long_double(obj, {"epoch", "EPOCH"}),
            get_string_as_long_double(obj, {"ec", "e", "EC"}),
            get_string_as_optional_long_double(obj, {"qr", "q", "QR"}),
            get_string_as_optional_long_double(obj, {"Tp", "TP"}),
            get_string_as_long_double(obj, {"om", "node", "OM"}),
            get_string_as_long_double(obj, {"w", "peri", "W"}),
            get_string_as_long_double(obj, {"in", "i", "IN"}),
            get_string_as_optional_long_double(obj, {"ma", "m", "MA", "M"}),
            get_string_as_optional_long_double(obj, {"a", "A"}),
            get_string_as_optional_long_double(obj, {"n", "N"}),
        };
    }
}