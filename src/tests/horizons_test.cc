#include "sbsearch/config.h"

#include <chrono>
#include <filesystem>
#include <string>
#include <thread>
#include <gtest/gtest.h>

#include "sbsearch/date.h"
#include "sbsearch/files.h"
#include "sbsearch/horizons.h"
#include "sbsearch/moving_target.h"
#include "sbsearch/ephemeris/ephemeris.h"
#include "tests/horizons_test_data.h"
#include "tests/env.h"

using sbsearch::ephemeris::Ephemeris;
using std::string;

namespace sbsearch::testing
{
    TEST(HorizonsTests, FormatCommandAndParameters)
    {
        // Jupiter barycenter
        MovingTarget target("599", false);
        EXPECT_EQ(Horizons::format_command(target), "COMMAND='599'");

        // Comet and ISO designations: expect NOFRAG and CAP
        target = MovingTarget("2P");
        EXPECT_EQ(Horizons::format_command(target),
                  "COMMAND='DES=2P;NOFRAG;CAP;'");

        EXPECT_EQ(Horizons::format_command(target, 60390),
                  "COMMAND='DES=2P;NOFRAG;CAP<2460390;'");

        target = MovingTarget("1I");
        EXPECT_EQ(Horizons::format_command(target, 61000),
                  "COMMAND='DES=1I;NOFRAG;CAP<2461000;'");

        target = MovingTarget("3D");
        EXPECT_EQ(Horizons::format_command(target, 55390),
                  "COMMAND='DES=3D;NOFRAG;CAP<2455390;'");

        target = MovingTarget("P/2001 YX127");
        EXPECT_EQ(Horizons::format_command(target, 59990),
                  "COMMAND='DES=P/2001 YX127;NOFRAG;CAP<2459990;'");

        target = MovingTarget("C/1995 O1");
        EXPECT_EQ(Horizons::format_command(target, 59990),
                  "COMMAND='DES=C/1995 O1;NOFRAG;CAP<2459990;'");

        // asteroids
        target = MovingTarget("AP");
        EXPECT_EQ(Horizons::format_command(target), "COMMAND='AP;'"); // not a comet like 1P, etc.

        target = MovingTarget("24");
        EXPECT_EQ(Horizons::format_command(target), "COMMAND='24;'");

        target = MovingTarget("europa");
        EXPECT_EQ(Horizons::format_command(target), "COMMAND='europa;'");

        target = MovingTarget("1999 JU3");
        EXPECT_EQ(Horizons::format_command(target), "COMMAND='DES=1999 JU3;'");

        target = MovingTarget("2003 QD112");
        EXPECT_EQ(Horizons::format_command(target), "COMMAND='DES=2003 QD112;'");

        // orbits
        target.orbit(OrbitalElements{
            2450200.5l,            // epoch
            0.8241907231263196l,   // eccentricity
            0.532013766859137l,    // perihelion distance
            2450077.480966184235l, // perihelion time
            89.14262290335057l,    // longitude of the ascending node
            326.0591239257098l,    // argument of perihelion
            4.247821264821585l,    // inclination
            std::nullopt,          // mean anomaly
            std::nullopt,          // semi-major axis
            std::nullopt,          // mean motion
        });
        EXPECT_EQ(Horizons::format_command(target), R"(COMMAND=';'
OBJECT='2003 QD112'
EPOCH=2450200.5
ECLIP=J2000
EC=0.8241907231263196
OM=89.14262290335057
W=326.0591239257098
IN=4.247821264821585
QR=0.532013766859137
TP=2450077.480966184235)");

        target.orbit(OrbitalElements{
            2450200.5l,          // epoch
            0.8241907231263196l, // eccentricity
            std::nullopt,        // perihelion distance
            std::nullopt,        // perihelion time
            89.14262290335057l,  // longitude of the ascending node
            326.0591239257098l,  // argument of perihelion
            4.247821264821585l,  // inclination
            1l,                  // mean anomaly
            2l,                  // semi-major axis
            std::nullopt,        // mean motion
        });
        EXPECT_EQ(Horizons::format_command(target), R"(COMMAND=';'
OBJECT='2003 QD112'
EPOCH=2450200.5
ECLIP=J2000
EC=0.8241907231263196
OM=89.14262290335057
W=326.0591239257098
IN=4.247821264821585
MA=1
A=2)");

        target.orbit(OrbitalElements{
            2450200.5l,          // epoch
            0.8241907231263196l, // eccentricity
            std::nullopt,        // perihelion distance
            std::nullopt,        // perihelion time
            89.14262290335057l,  // longitude of the ascending node
            326.0591239257098l,  // argument of perihelion
            4.247821264821585l,  // inclination
            1l,                  // mean anomaly
            std::nullopt,        // semi-major axis
            0.012l,              // mean motion
        });
        EXPECT_EQ(Horizons::format_command(target), R"(COMMAND=';'
OBJECT='2003 QD112'
EPOCH=2450200.5
ECLIP=J2000
EC=0.8241907231263196
OM=89.14262290335057
W=326.0591239257098
IN=4.247821264821585
MA=1
N=0.012)");
    }

    TEST(HorizonsTests, FormatQuery)
    {
        MovingTarget target("2P");
        string command = Horizons::format_command(target, Date("2024-01-01").mjd());
        EXPECT_EQ(
            Horizons::format_query(command,
                                   "I41",
                                   Date("2024-01-01"),
                                   Date("2024-02-01"),
                                   "1d"),
            R"(!$$SOF
MAKE_EPHEM=YES
COMMAND='DES=2P;NOFRAG;CAP<2460310;'
EPHEM_TYPE=OBSERVER
CENTER='I41'
START_TIME='2024-01-01 00:00:00'
STOP_TIME='2024-02-01 00:00:00'
STEP_SIZE='1d'
QUANTITIES='1,9,19,20,23,24,27,37,41,47'
REF_SYSTEM='ICRF'
CAL_FORMAT='JD'
CAL_TYPE='M'
TIME_DIGITS='MINUTES'
ANG_FORMAT='DEG'
APPARENT='AIRLESS'
RANGE_UNITS='AU'
SUPPRESS_RANGE_RATE='NO'
SKIP_DAYLT='NO'
SOLAR_ELONG='0,180'
EXTRA_PREC='YES'
R_T_S_ONLY='NO'
CSV_FORMAT='YES'
OBJ_DATA='YES'
)");
    }

    TEST(HorizonsTests, Parse)
    {
        /////////////////////////////////////////
        // Test with 10P/Tempel 2 ephemeris file, retrieved 2026 Aug 20

        // get the ephemeris data
        Ephemeris::Data data = Horizons::parse(tempel2_test_response);

        EXPECT_EQ(data.size(), 680);
        EXPECT_FLOAT_EQ(data[0].mjd, 2454985.767187500 - 2400000.5);
        EXPECT_FLOAT_EQ(data[0].tmtp.value(), 2454985.767187500 - 2455382.3270443724);
        EXPECT_FLOAT_EQ(data[1].ra, 168.87820822);
        EXPECT_FLOAT_EQ(data[3].dec, 16.541168949);
        EXPECT_FLOAT_EQ(data[4].mu, 0.3393786);
        EXPECT_FLOAT_EQ(data[5].mu_theta, 127.78823);
        EXPECT_FLOAT_EQ(data[19].rh, 3.285690973867);
        EXPECT_FLOAT_EQ(data[40].delta, 3.71848411175778);
        EXPECT_FLOAT_EQ(data[100].phase, 7.2982);
        EXPECT_FLOAT_EQ(data[64].unc_a.value(), 0.120);
        EXPECT_FLOAT_EQ(data[65].unc_b.value(), 0.030);
        // theta is measured CW from E
        EXPECT_FLOAT_EQ(data[66].unc_theta.value(), 90 - (-18.244));
        EXPECT_FLOAT_EQ(data[202].selong.value(), 18.8081);
        EXPECT_FLOAT_EQ(data[215].true_anomaly.value(), 255.7046);
        EXPECT_FLOAT_EQ(data[325].sangle.value(), 287.628 - 180);
        EXPECT_FLOAT_EQ(data[553].vangle.value(), 272.728 - 180);
        EXPECT_FLOAT_EQ(data[679].vmag.value(), 14.460);
    }

    TEST(HorizonsTests, QueryAndParseRemote)
    {
        if (env->skip_remote())
            GTEST_SKIP() << "Skipping remote test";

        /////////////////////////////////////////
        // Test Ceres's approx position, no cache
        MovingTarget target("1");
        string center = "I41";
        Date start_date = Date("2005-07-01");
        Date stop_date = Date("2005-07-02");
        string time_step = "1d";

        Horizons horizons(target, center, start_date, stop_date, time_step, false);
        fs::path fn = generate_cache_file_name(horizons.parameters());

        // clear previously cached data
        if (fs::exists(fn))
            fs::remove(fn);
        EXPECT_FALSE(fs::exists(fn));

        // get the ephemeris data
        Ephemeris eph(target, horizons.get_ephemeris_data());

        // within a degree is fine for this test; reference values are from the Minor Planet Center
        EXPECT_EQ(eph.num_vertices(), 2);
        EXPECT_NEAR(eph.data(0).ra, 220.65, 1);
        EXPECT_NEAR(eph.data(0).dec, -10.52, 1);

        // verify the data was not cached
        EXPECT_FALSE(fs::exists(fn));

        ///////////////////////////////////
        // Run an Encke query with caching
        horizons.target(MovingTarget("2P"));
        horizons.cache(true);

        // clear previously cached data
        fn = generate_cache_file_name(horizons.parameters());
        if (fs::exists(fn))
            fs::remove(fn);
        EXPECT_FALSE(fs::exists(fn));

        // query horizons and expect a new cache file
        eph = Ephemeris(target, horizons.get_ephemeris_data());
        EXPECT_TRUE(fs::exists(fn));
        EXPECT_EQ(eph.num_vertices(), 2);

        // get a copy of the query data
        string table = string(horizons.table());

        // retrieve the cached data and expect it to match
        horizons.get_ephemeris_data();
        EXPECT_EQ(table, horizons.table());

        // now, retrieve a fresh (uncached) ephemeris, it should not match the
        // last data due to a difference in header time stamps
        horizons.cache(false);
        horizons.get_ephemeris_data();
        string new_table = string(horizons.table());
        EXPECT_NE(table, new_table);

        // query with an orbit
        target = MovingTarget("Example");
        target.orbit(OrbitalElements{
            2450200.5l,            // epoch
            0.8241907231263196l,   // eccentricity
            0.532013766859137l,    // perihelion distance
            2450077.480966184235l, // perihelion time
            89.14262290335057l,    // longitude of the ascending node
            326.0591239257098l,    // argument of perihelion
            4.247821264821585l,    // inclination
            std::nullopt,          // mean anomaly
            std::nullopt,          // semi-major axis
            std::nullopt,          // mean motion
        });
        horizons.target(target);
        eph = Ephemeris(target, horizons.get_ephemeris_data());
        EXPECT_EQ(eph.data(1).ra, 250.568202312);
        EXPECT_EQ(eph.data(1).dec, -21.245005886);
    }

    TEST(HorizonsTests, ParseFailuresRemote)
    {
        if (env->skip_remote())
            GTEST_SKIP() << "Skipping remote tests";

        // missing $$EOE
        EXPECT_THROW(Horizons::parse("$$SOE\n"), std::runtime_error);

        // missing $$SOE
        EXPECT_THROW(Horizons::parse("$$EOE\n"), std::runtime_error);

        // a query for major body jupiter is ambiguous
        string parameters = Horizons::format_query("COMMAND='jupiter'",
                                                   "I41",
                                                   Date("2005-07-01"),
                                                   Date("2005-07-02"),
                                                   "1d");
        EXPECT_THROW(Horizons::query(parameters, false), std::runtime_error);

        // A failed query should not be cached
        fs::path fn = generate_cache_file_name(parameters);
        EXPECT_FALSE(fs::exists(fn));
    }
}