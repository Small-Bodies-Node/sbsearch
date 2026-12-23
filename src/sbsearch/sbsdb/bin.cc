#include <algorithm>
#include <iterator>
#include <future>
#include <map>
#include <string>
#include <string_view>
#include <thread>
#include <utility>
#include <vector>
#include <s2/s2cell_id.h>

#include "sbsearch/indexer.h"
#include "sbsearch/queue.h"
#include "sbsearch/sbsearch.h"
#include "sbsearch/sbsdb/bin.h"
#include "sbsearch/sbsdb/postgresql.h"

using std::pair;
using std::string;
using std::string_view;
using std::vector;

namespace sbsearch::sbsdb::bin
{
    vector<double> bin_edges(const double start, const double stop, const int bins)
    {
        vector<double> edges(bins + 1, (stop - start) / bins);
        edges[0] = start;
        std::partial_sum(edges.begin(), edges.end(), edges.begin());
        return edges;
    }

    template <typename DB>
    pair<vector<double>, vector<int>> observations_by_date(DB *db, const double mjd_start, const double mjd_stop, const int bins)
    {
        auto rows = db->template get_many<int, int>(
            "SELECT WIDTH_BUCKET(mjd_start, $1, $2, $3), COUNT(mjd_start) "
            "FROM observations GROUP BY 1 ORDER BY 1;",
            mjd_start,
            mjd_stop,
            bins);

        vector<int> count(bins + 2);
        for (const auto &row : rows)
            count[row.first] = row.second;

        auto edges = bin_edges(mjd_start, mjd_stop, bins);
        return {edges, count};
    };

    template <typename DB>
    pair<vector<double>, vector<int>> observations_by_date(DB *db, string_view source, const double mjd_start, const double mjd_stop, const int bins)
    {
        auto rows = db->template get_many<int, int>(
            "SELECT WIDTH_BUCKET(mjd_start, $1, $2, $3), COUNT(mjd_start) "
            "FROM observations WHERE source = $4 GROUP BY 1 ORDER BY 1;",
            mjd_start,
            mjd_stop,
            bins,
            source);

        vector<int> count(bins + 2);
        for (const auto &row : rows)
            count[row.first] = row.second;

        auto edges = bin_edges(mjd_start, mjd_stop, bins);
        return {edges, count};
    };

    template <typename DB>
    map<string, int> observations_by_s2level(DB *db,
                                             const double mjd_start,
                                             const double mjd_stop,
                                             const int level,
                                             const int threads)
    {
        Indexer::Options options;
        options.min_spatial_level(level);
        options.max_spatial_level(level);

        map<string, int> cell_count;
        auto n = sbsdb::count::observations(&db_, 0, 100000);
        if (n == 0)
            return cell_count;

        ProgressPercent widget(n);
        widget.status(false);

        const int chunk = 100'000;
        int64_t offset = 0;
        unsigned int row_count;
        do
        {
            row_count = 0;

            // process an observation queue in threads
            Queue<std::pair<int64_t, string>> queue;
            vector<std::packaged_task<IndexFovTaskResult(
                Queue<std::pair<int64_t, string>> &,
                const Indexer::Options &)>>
                tasks;
            vector<std::future<IndexFovTaskResult>> results;
            for (unsigned int i = 0; i < threads; i++)
            {
                tasks.emplace_back(index_fov_task_);
                results.push_back(tasks.back().get_future());
            }

            vector<std::thread> workers;
            for (auto &task : tasks)
                workers.emplace_back(std::move(task), std::ref(queue), options);

            // queue up the next chunk of ids and terms
            for (auto next : sbsdb::get::all_observations_fov(&db_, chunk, offset))
                queue.put(next);
            queue.finish();

            // join threads, save results to the database
            for (unsigned int i = 0; i < threads(); i++)
            {
                workers[i].join();
                auto [ids, terms] = results[i].get();
                for (auto const &term : terms)
                    cell_count[term]++;
            }

            offset += count;
            widget += count;
            widget.status(false);
        } while (count > 0);

        for (int i = 0; i < 6; i++)
        {
            S2CellId begin = S2CellId::FromFace(i).child_begin();
            S2CellId end = S2CellId::FromFace(i).child_end();

            for (S2CellId cell = begin; cell != end; cell = cell.next())
                cells.push_back(cell);
        }

        def cell_sky_coverage(fovs, level):
    counter = Counter()
    indexer = s2.S2RegionTermIndexer()
    indexer.set_fixed_level(level)

    tri = ProgressTriangle(1, logger)
    for region in fovs:
        terms = indexer.GetIndexTerms(region, "")
        counter.update(terms)
        tri.update()

    cells = []
    count = []
    fov = []
    for cell, n in counter.items():
        cells.append(cell)
        count.append(n)
        ra, dec = np.degrees(term_to_cell_vertices(cell))
        fov.append(radec_to_fov(ra, dec))

    return np.array(cells), np.array(count), np.array(fov)
    }

    template pair<vector<double>, vector<int>> observations_by_date(Postgresql *, const double, const double, const int);
    template pair<vector<double>, vector<int>> observations_by_date(Postgresql *, string_view source, const double, const double, const int);
}