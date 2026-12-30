#ifndef SBSDB_CONFIGURATION_H_
#define SBSDB_CONFIGURATION_H_

#include <tuple>
#include "sbsearch/indexer.h"

using namespace sbsearch;

namespace sbsearch::sbsdb
{
    struct Configuration
    {
        Indexer::Options indexer;

        /** Observations table partitioning scheme.
         *
         * Tables are partitioned on mjd_start, given a range and table size.
         *
         */
        struct PartitionOptions
        {
            unsigned int mjd_start = 50'000;
            unsigned int mjd_stop = 70'000;
            unsigned int size = 20'000; // days

            bool verify() const
            {
                if (mjd_stop <= mjd_start)
                    return false;
                if ((mjd_stop - mjd_start) / size > 1000)
                    return false;
                return true;
            }
        } partition;

        bool operator==(const Configuration &other) const
        {
            return (
                std::tie(indexer,
                         partition.mjd_start,
                         partition.mjd_stop,
                         partition.size) ==
                std::tie(other.indexer,
                         other.partition.mjd_start,
                         other.partition.mjd_stop,
                         other.partition.size));
        };
    };
};

#endif // SBSDB_CONFIGURATION_H_
