#ifndef SBSDB_SBSDB_TEST_H_
#define SBSDB_SBSDB_TEST_H_

#include <gtest/gtest.h>

#include "sbsearch/sbsdb/configuration.h"
#include "sbsearch/sbsdb/postgresql.h"

using namespace sbsearch;
using namespace sbsearch::sbsdb;

namespace sbsearch::sbsdb::testing
{
    class SBSearchDatabaseTest : public ::testing::Test
    {
    protected:
        void SetUp() override
        {
            db.execute(R"(
                DROP TABLE IF EXISTS configuration;
                DROP TABLE IF EXISTS found;
                DROP TABLE IF EXISTS ephemerides;
                DROP TABLE IF EXISTS observatories;
                DROP TABLE IF EXISTS moving_targets;
                DROP TABLE IF EXISTS observations;
                DROP TABLE IF EXISTS observations_product_id_registry;
            )");
            config.partition.mjd_start = 0;
            config.partition.mjd_stop = 100'000;
            config.partition.size = 50'000;
            db.setup_tables(config);
        }

        sbsdb::Configuration config;
        Postgresql db{"dbname=sbsearch_test"};
    };
}

#endif // SBSDB_SBSDB_TEST_H_