#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>

#include "sbsearch/config.h"
#include "sbsearch/ephemeris/ephemeris.h"
#include "sbsearch/files.h"
#include "sbsearch/horizons.h"
#include "sbsearch/moving_target.h"
#include "sbsearch/sbsearch.h"
#include "sbsearch/sbsdb/add.h"
#include "sbsearch/sbsdb/get.h"
#include "sbsearch/sbsdb/postgresql.h"
#include "sbs-ephemeris/add.h"
#include "sbs-ephemeris/arguments.h"
#include "sbs-ephemeris/get.h"

using namespace sbsearch;

using sbsearch::ephemeris::Ephemeris;
using std::cerr;
using std::cout;
using std::endl;
using std::string;

namespace sbsearch::sbs_ephemeris
{
    template <typename DB>
    void add(const Arguments &args, SBSearch<DB> &sbs)
    {
        // ephemeris date range is from command line or observations date range
        auto range = sbsdb::get::observations_date_range(sbs.db());
        if ((args.action != "remove") && (!args.start_date || !args.stop_date) && (!range.first || !range.second))
            throw CliError("observations database is empty: --start and --stop are required");

        const Date start_date = args.start_date ? args.start_date.value() : range.first.value();
        const Date stop_date = args.stop_date ? args.stop_date.value() : range.second.value();

        MovingTarget target = sbsdb::get::moving_target(sbs.db(), args.target, !args.major_body);
        if (!target.moving_target_id())
        {
            sbsdb::add::moving_target(sbs.db(), target);
            cout << "Added moving target " << target.designation()
                 << " to the database with ID " << target.moving_target_id().value()
                 << "." << endl;
        }

        int count;
        if (!args.file.empty())
            count = add_from_file(args.file, target, sbs);
        else
        {
            count = add_from_horizons(target,
                                      start_date,
                                      stop_date,
                                      args.step_size,
                                      args.cache,
                                      sbs);
        }

        if (count == 0)
            throw EphemerisError("empty ephemeris data");
        else
            cout << "Added " << count << " ephemeris epochs.\n\n";
    }

    template <typename DB>
    int add_from_file(string_view file, MovingTarget &target, SBSearch<DB> &sbs)
    {
        cout << "Reading ephemeris from file " << file << ".\n";
        string table = read_file(file);
        Ephemeris eph = Ephemeris(target, Horizons::parse(table));
        sbs.add_ephemeris(eph);
        return eph.num_vertices();
    }

    template <typename DB>
    int add_from_horizons(const MovingTarget &target,
                          const Date &start_date,
                          const Date &stop_date,
                          string_view step_size,
                          bool cache,
                          SBSearch<DB> &sbs)
    {
        cout << "Fetching ephemeris from Horizons for " << target.designation() << " from "
             << start_date.iso() << " to " << stop_date.iso()
             << " with step size " << step_size
             << "." << endl;

        Ephemeris eph(target, get_from_horizons(target, "500@399", start_date, stop_date, step_size, cache));
        sbs.add_ephemeris(eph);
        return eph.num_vertices();
    }

    template void add(const Arguments &, SBSearch<sbsdb::Postgresql> &);
    template int add_from_file(string_view, MovingTarget &, SBSearch<sbsdb::Postgresql> &);
    template int add_from_horizons(const MovingTarget &, const Date &, const Date &,
                                   string_view, bool, SBSearch<sbsdb::Postgresql> &);
}