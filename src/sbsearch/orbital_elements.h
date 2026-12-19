#ifndef SBS_ORBITAL_ELEMENTS_H_
#define SBS_ORBITAL_ELEMENTS_H_

#include <optional>
#include <string>
#include <string_view>
#include <boost/json.hpp>

using std::optional;
using std::string;
using std::string_view;

namespace sbsearch
{
    // Tied to Horizons format for heliocentric ecliptic elements.
    //
    //     EPOCH ..  Julian Day Number of osculating elements (TDB timescale, JDTDB)
    //     EC .....  Eccentricity
    //     QR .....  Perihelion distance (au)
    //     TP .....  Perihelion Julian Day Number
    //     OM .....  Longitude of ascending node (DEGREES) wrt IAU76/80 ecliptic
    //     W ......  Argument of perihelion (DEGREES) with respect to IAU76/80 ecliptic
    //     IN .....  Inclination (DEGREES) with respect to IAU76/80 ecliptic
    //     MA .....  Mean anomaly (DEGREES)
    //     A ......  Semi-major axis (au)
    //     N ......  Mean motion (DEG/DAY)
    //
    // Specify epoch, ec, om, w, in and one of {TP, QR}, {MA, A} or {MA, N}.
    //
    // Must be in J2000 reference frame: IAU76/80 J2000 obliquity of 84381.448
    // arcsec relative to the ICRF.
    struct OrbitalElements
    {
        long double epoch;        // Julian day, TDB
        long double ec;           // dimensionless
        optional<long double> qr; // au
        optional<long double> Tp; // Julian day
        long double om;           // degrees
        long double w;            // degrees
        long double in;           // degrees
        optional<long double> ma; // degrees
        optional<long double> a;  // au
        optional<long double> n;  // degrees/day

        // Are the minimum necessary elements defined?
        bool is_complete() const;
    };

    // Test for equality between two OrbitalElements objects.
    bool operator==(const OrbitalElements &a, const OrbitalElements &b);

    // Test for inequality between two OrbitalElements objects.
    bool operator!=(const OrbitalElements &a, const OrbitalElements &b);

    // Write orbital elements to a stream using key=value pairs.
    std::ostream &operator<<(std::ostream &os, const OrbitalElements &orbit);

    // Read orbital elements from a stream.  Each line is a single key-value
    // pair, separated by "=".  Key names are the same as Horizons format, case
    // insensitive.
    std::istream &operator>>(std::istream &is, OrbitalElements &orbit);
}

namespace boost::json
{
    /** OrbitalElements to JSON object.
     *
     * All values are converted to strings to preserve long double precision.
     *
     * {
     *   "description": string,
     *   "epoch": string,
     *   "ec": string,
     *   "qr": string or null,
     *   "Tp": string or null,
     *   "om": string,
     *   "w": string,
     *   "in": string,
     *   "ma": string or null,
     *   "a": string or null,
     *   "n": string or null,
     * }
     */
    void tag_invoke(const value_from_tag &, value &jv, const sbsearch::OrbitalElements &orbit);

    // JSON object to OrbitalElements.
    sbsearch::OrbitalElements tag_invoke(const value_to_tag<sbsearch::OrbitalElements> &, const value &jv);
}

#endif
