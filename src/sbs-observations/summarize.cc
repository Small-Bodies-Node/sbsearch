#include <algorithm>
#include <iostream>
#include <string>
#include <vector>

#include "sbsearch/date.h"
#include "sbsearch/logging.h"
#include "sbsearch/progress_widgets.h"
#include "sbsearch/sbsearch.h"
#include "sbsearch/sbsdb/bin.h"
#include "sbsearch/sbsdb/get.h"
#include "sbsearch/sbsdb/postgresql.h"
#include "sbs-observations/arguments.h"
#include "sbs-observations/summarize.h"

using std::cerr;
using std::cout;
using std::string;
using std::vector;

namespace sbsearch::sbs_observations
{
    // generate a summary of observation coverage over the date range
    template <typename DB>
    void summarize(const Arguments &args, SBSearch<DB> &sbs)
    {
        vector<string> sources(args.sources);
        if (sources.empty())
            sources = sbsdb::get::sources(sbs.db());

        auto range = sbsdb::get::observations_date_range(sbs.db());
        if (!range.first)
        {
            cout << "No observations to summarize.\n";
            exit(0);
        }

        const double mjd_start = args.start_date ? args.start_date.value().mjd() : range.first.value();
        const double mjd_stop = args.stop_date ? args.stop_date.value().mjd() : range.second.value();

        if (mjd_start >= mjd_stop)
        {
            cout << "Start date is after stop date.  No observations to summarize.\n";
            exit(0);
        }

        // set up histogram parameters
        const int n_bins = 100;
        const double step = (mjd_stop - mjd_start) / n_bins;

        cout << "Summarizing observation coverage over the date range "
             << Date(mjd_start).iso() << " to " << Date(mjd_stop).iso()
             << ", " << step << " day step size.\n\n";

        for (string_view source : sources)
        {
            const auto &[edges, count] = sbsdb::bin::observations_by_date(sbs.db(), source, mjd_start, mjd_stop, n_bins);
            string h(n_bins, '-');
            std::transform(std::next(count.begin()), std::prev(count.end()), h.begin(), [](auto i)
                           { return (i > 0) ? '+' : '-'; });

            cout << ((source == "") ? "all sources" : source)
                 << "  "
                 << std::accumulate(std::next(count.begin()), std::prev(count.end()), 0)
                 << "  "
                 << h << "\n\n";
        }
    }

    template void summarize(const Arguments &, SBSearch<sbsdb::Postgresql> &);
}