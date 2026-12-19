#include <future>
#include <iostream>
#include <string>
#include <thread>
#include <utility>
#include <vector>
#include <s2/s2cell_id.h>
#include <s2/s2polygon.h>
#include <s2/s2region_term_indexer.h>

#include "sbsearch/cli.h"
#include "sbsearch/indexer.h"
#include "sbsearch/logging.h"
#include "sbsearch/observation.h"
#include "sbsearch/progress_widgets.h"
#include "sbsearch/queue.h"
#include "sbsearch/sbsdb.h"
#include "sbsearch/sbsearch.h"
#include "sbsearch/polygons.h"
#include "sbsearch/vertices.h"

using sbsearch::sbsdb::Postgresql;
using std::endl;
using std::string;
using std::vector;

namespace sbsearch
{
    // Pick observation_id and FOV string from a queue, save the ID and index terms.
    IndexFovTaskResult index_fov_task_(Queue<std::pair<int64_t, string>> &queue,
                                       const Indexer::Options &options)
    {
        vector<int64_t> observations_ids;
        vector<Observation::Terms> observations_terms;
        Indexer indexer(options);

        S2Polygon polygon;
        bool running = true;
        while (running)
        {
            auto next = queue.next();

            // No item... is it finished?  Done!  Else, repeat!
            if (!next)
            {
                if (queue.finished())
                    running = false;
                continue;
            }

            // generate index terms
            auto const &[obsid, fov] = next.value();
            make_polygon_simple(make_vertices(fov), polygon);
            auto terms = indexer.terms(Indexer::index, polygon);
            observations_ids.push_back(obsid);
            observations_terms.push_back(std::move(terms));
        }

        return {observations_ids, observations_terms};
    }

    template <typename SBSDB>
    void SBSearch<SBSDB>::reindex_database_terms(const Indexer::Options &options)
    {
        sbsdb::update::indexer_options(&db_, options);
        Logger::warning() << "Database configuration has been updated." << endl;
        indexer_ = Indexer(options);

        auto n = sbsdb::count::observations(&db_, 0, 100000);
        if (n == 0)
        {
            cli::message::info("No observations to re-index.");
            return;
        }

        cli::message::info("Re-indexing " + std::to_string(n) + " observations.");

        db_.drop_observations_indices();

        const int chunk = 10000;

        ProgressPercent widget(n);
        widget.status(false);

        int64_t offset = 0;
        unsigned int count;
        do
        {
            count = 0;

            // process an observation queue in threads
            Queue<std::pair<int64_t, string>> queue;
            vector<std::packaged_task<IndexFovTaskResult(
                Queue<std::pair<int64_t, string>> &,
                const Indexer::Options &)>>
                tasks;
            vector<std::future<IndexFovTaskResult>> results;
            for (unsigned int i = 0; i < threads(); i++)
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
                auto [observations_ids, observations_terms] = results[i].get();
                sbsdb::update::observations(&db_, observations_ids, observations_terms);
                count += observations_ids.size();
            }

            offset += count;
            widget += count;
            widget.status(false);
        } while (count > 0);

        std::cout << "\nCreating observation indices." << endl;
        db_.create_observations_indices();
        Logger::info() << "\n\nRe-indexed " << widget.count() << " observations." << endl;
    }

    // Pick Observation from a queue, index the FOV and center, as needed.
    void add_missing_indices_(Queue<Observation *> &queue, const Indexer::Options &options)
    {
        Indexer indexer(options);

        S2RegionTermIndexer::Options center_indexer_options;
        center_indexer_options.set_min_level(S2CellId::kMaxLevel);
        center_indexer_options.set_max_level(S2CellId::kMaxLevel);
        center_indexer_options.set_index_contains_points_only(true);
        S2RegionTermIndexer center_indexer = S2RegionTermIndexer(center_indexer_options);

        bool running = true;
        while (running)
        {
            auto next = queue.next();

            // No item... is it finished?  Done!  Else, repeat!
            if (!next)
            {
                if (queue.finished())
                    running = false;
                continue;
            }

            // generate index terms
            Observation *observation = next.value();

            if (observation->terms().size() == 0)
                observation->terms(indexer.terms(Indexer::index, *observation));

            if (!observation->center())
            {
                vector<S2Point> points = make_vertices(observation->fov());
                const S2Point point = (points[0] / 4 + points[1] / 4 + points[2] / 4 + points[3] / 4).Normalize();
                observation->center(center_indexer.GetIndexTerms(point, "")[0]);
            }
        }
    }

    template <typename SBSDB>
    void SBSearch<SBSDB>::index_observations(Observations &observations)
    {
        Logger::debug() << "Indexing " << observations.size() << " observations." << endl;

        // queue up observations for indexing
        Queue<Observation *> queue;
        for (auto &observation : observations.data)
            queue.put(&observation);
        queue.finish();

        unsigned int n_threads = threads();

        vector<std::thread> threads;
        for (unsigned int i = 0; i < n_threads; i++)
            threads.emplace_back(add_missing_indices_, std::ref(queue), indexer_options());

        // join threads
        for (unsigned int i = 0; i < n_threads; i++)
            threads[i].join();
    }

    template void SBSearch<Postgresql>::reindex_database_terms(const Indexer::Options &);
    template void SBSearch<Postgresql>::index_observations(Observations &);
}