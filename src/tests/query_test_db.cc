#include "sbsearch/config.h"

#include <chrono>
#include <cmath>
#include <iostream>
#include <optional>
#include <random>
#include <string>
#include <vector>
#include "sbsearch/s2/s1angle.h"
#include "sbsearch/s2/s2point.h"
#include "sbsearch/s2/s2latlng.h"

#include "sbsearch/date.h"
#include "sbsearch/horizons.h"
#include "sbsearch/indexer.h"
#include "sbsearch/found.h"
#include "sbsearch/logging.h"
#include "sbsearch/moving_target.h"
#include "sbsearch/observation.h"
#include "sbsearch/sbsearch.h"
#include "sbsearch/sbsdb.h"
#include "sbsearch/test_db.h"
#include "sbsearch/ephemeris/ephemeris.h"
#include "sbsearch/polygons.h"

#define N_COMETS 3
#define FIXED_SEARCH true
#define ENCKE_SEARCH false
#define PARALLAX_SEARCH true
#define MAX_SPATIAL_QUERY_CELLS 8

using namespace sbsearch;

using sbsearch::ephemeris::Ephemeris;
using std::cerr;
using std::cout;
using std::endl;
using std::vector;

// ra, dec in deg, rate in deg/day
Ephemeris get_ephemeris(const double mjd0, const double mjd1, const double step,
                        const double ra0, const double dec0,
                        const double ra_rate, const double dec_rate,
                        const double delta, const double tp)
{
    static int moving_target_id = 0;
    double ra = ra0, dec = dec0;
    double dec_dir = 1;
    Ephemeris::Data data;

    moving_target_id++;

    for (double mjd = mjd0 - step; mjd < mjd1 + step; mjd += step)
    {
        data.push_back({
            .mjd = mjd,
            .tmtp = mjd - tp,
            .ra = ra,
            .dec = dec,
            .rh = delta + 1,
            .delta = delta,
            .phase = 1,
        });
        ra += ra_rate * std::cos(dec * PI / 180) * step;
        dec += dec_dir * dec_rate * step;
        if (dec > 90)
        {
            dec = 90 - (dec - 90);
            dec_dir *= -1;
            ra += 180;
        }
        else if (dec < -90)
        {
            dec = -90 - (dec + 90);
            dec_dir *= -1;
            ra += 180;
        }

        if (ra > 180)
        {
            ra -= 360;
        }
        else if (ra < -180)
        {
            ra += 360;
        }
    }

    MovingTarget target("Target " + std::to_string(moving_target_id), moving_target_id, true);
    return Ephemeris(target, data);
}

Ephemeris get_random_ephemeris(const std::pair<optional<double>, optional<double>> &date_range)
{
    // -1000 to 1000 arcsec/hr --> deg/day
    const double dec_rate = std::copysign((std::pow(10, 3 * (float)std::rand() / RAND_MAX)) / 3600 * 24, std::rand() - 0.5);
    const double ra_rate = std::copysign((std::pow(10, 3 * (float)std::rand() / RAND_MAX)) / 3600 * 24, std::rand() - 0.5);
    const double rate = std::hypot(ra_rate, dec_rate);
    const double delta = std::pow(10, (float)std::rand() / RAND_MAX - 1);
    const double tp = ((float)std::rand() / RAND_MAX - 0.5) * 365 * 5 + 59103.0;
    Logger::info() << "- μ = " << rate << " deg/day (" << ra_rate << ", " << dec_rate << ")" << endl;
    Logger::info() << "- Δ = " << delta << " au" << endl;

    const double step = 1; // days
    const double ra0 = -ra_rate;
    const double dec0 = -dec_rate;

    return get_ephemeris(date_range.first.value(), date_range.second.value(), step, ra0, dec0, ra_rate, dec_rate, delta, tp);
}

Ephemeris get_fixed_ephemeris(const std::pair<optional<double>, optional<double>> &date_range)
{
    double ra_rate, dec_rate;
    ra_rate = FOV_WIDTH / CADENCE;
    dec_rate = 0;
    double rate = std::hypot(ra_rate, dec_rate);
    printf("\n- μ = %f deg/day (%f, %f) \n", rate, ra_rate, dec_rate);

    double step = 1.0; // days
    double ra0 = 0.1 - ra_rate;
    double dec0 = -dec_rate;

    return get_ephemeris(date_range.first.value(), date_range.second.value(), step, ra0, dec0, ra_rate, dec_rate, 1, 59103.0);
}

template <typename DB>
Founds query_sbs(SBSearch<DB> &sbs, const Ephemeris &eph)
{
    Logger::info() << "Querying " << eph.num_segments() << " ephemeris segments." << endl;

    auto t0 = std::chrono::steady_clock::now();
    Founds founds = sbs.search_observations(eph, {.parallax = PARALLAX_SEARCH, .max_spatial_query_cells = MAX_SPATIAL_QUERY_CELLS});
    std::chrono::duration<double> diff = std::chrono::steady_clock::now() - t0;

    Logger::info() << "Found " << founds.size() << " observation" << (founds.size() == 1 ? "" : "s")
                   << " in " << diff.count() << " seconds." << endl;

    return founds;
}

template <typename DB>
void query_test_db(string url)
{
    SBSearch<DB> sbs(url, {.log_file = "sbsearch_test.log", .log_level = LogLevel::DEBUG});

    // get date range for query
    const auto date_range = sbsdb::get::observations_date_range(sbs.db(), "test source");
    if (!date_range.first)
        throw DatabaseError("no observations in database to search\n");

    if (FIXED_SEARCH)
    {
        Logger::info() << "Single point test." << endl;
        Observations observations = sbs.search_observations(S2LatLng::FromDegrees(0, 0.1).ToPoint());
        observations.format.show_fov = true;
        cout << "\n"
             << observations << "\n";
    }

    Logger::info() << "Generating " << (date_range.second.value() - date_range.first.value()) / 365.25
                   << "-year long ephemerides" << endl;

    std::srand(23);
    Founds founds;
    for (int i = 0; i < N_COMETS; ++i)
    {
        Ephemeris eph = get_random_ephemeris(date_range);
        founds.append(query_sbs(sbs, eph));
    }

    if (ENCKE_SEARCH)
    {
        MovingTarget encke("2P");
        Horizons horizons(encke,
                          "500@399",
                          Date(*date_range.first),
                          Date(*date_range.second),
                          "1d",
                          true);
        Ephemeris eph(encke, horizons.get_ephemeris_data());
        founds.append(query_sbs(sbs, eph));
    }
    cout << "\n";
    cout << founds;
    cout << "\n\n";
}

int main(int argc, char **argv)
{
    query_test_db<sbsdb::Postgresql>("postgresql:///sbsearch_test_db");
    return 0;
}