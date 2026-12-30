#include <gtest/gtest.h>

#include "tests/sbsdb/sbsdb_test.h"
#include "sbsearch/sbsdb/configuration.h"
#include "sbsearch/sbsdb/get.h"
#include "sbsearch/sbsdb/update.h"
#include "sbsearch/indexer.h"

using namespace sbsearch;
using namespace sbsearch::sbsdb;

namespace sbsearch::sbsdb::testing
{
    // SBSearchDatabaseTest fixture defined in sbsdb_test.cc

    TEST_F(SBSearchDatabaseTest, ConfigurationIO)
    {
        Configuration config = get::configuration(&db);

        EXPECT_EQ(config.indexer.max_spatial_index_cells(), 30);
        EXPECT_EQ(config.indexer.max_spatial_level(), 12);
        EXPECT_EQ(config.indexer.min_spatial_level(), 4);
        EXPECT_EQ(config.partition.mjd_start, 0);
        EXPECT_EQ(config.partition.mjd_stop, 100'000);
        EXPECT_EQ(config.partition.size, 50'000);

        // change everything and verify
        Configuration new_config;
        new_config.indexer.max_spatial_index_cells(10);
        new_config.indexer.max_spatial_level(11);
        new_config.indexer.min_spatial_level(6);
        new_config.partition.mjd_start = 55'000;
        new_config.partition.mjd_stop = 60'000;
        new_config.partition.size = 1'000;
        update::configuration(&db, new_config);
        EXPECT_TRUE(new_config == get::configuration(&db));
    }
}