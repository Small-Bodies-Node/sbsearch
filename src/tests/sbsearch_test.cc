#include "sbsearch/config.h"

#include <iostream>
#include <string>
#include <vector>
#include <gtest/gtest.h>
#include <s2/s2latlng.h>
#include <s2/s2point.h>
#include <s2/s2polygon.h>

#include "sbsearch/constants.h"
#include "sbsearch/exceptions.h"
#include "sbsearch/indexer.h"
#include "sbsearch/observation.h"
#include "sbsearch/polygons.h"
#include "sbsearch/query_info.h"
#include "sbsearch/sbsdb.h"
#include "sbsearch/sbsearch.h"
#include "sbsearch/vertices.h"
#include "sbsearch/ephemeris/ephemeris.h"

using sbsearch::make_polygon;
using sbsearch::ephemeris::Ephemeris;
using std::endl;
using std::vector;

namespace sbsearch::testing
{
    class SBSearchTest : public ::testing::Test
    {
    protected:
        void SetUp() override
        {
            ConfigureTables();
            AddData();
            setup_time = Date::now();
        }

        void TearDown() override
        {
            TruncateTables();
        }

        ~SBSearchTest() override
        {
            TruncateTables();
        }

        void TruncateTables()
        {
            sbs.db()->execute(R"(
                TRUNCATE TABLE found RESTART IDENTITY;
                TRUNCATE TABLE ephemerides RESTART IDENTITY;
                TRUNCATE TABLE observatories RESTART IDENTITY;
                TRUNCATE TABLE moving_targets RESTART IDENTITY;
                TRUNCATE TABLE observations RESTART IDENTITY;
                TRUNCATE TABLE observations_product_id_registry RESTART IDENTITY;
            )");
        }

        void ConfigureTables()
        {
            config.indexer.max_spatial_index_cells(8);
            config.indexer.max_spatial_resolution(10 * DEG);
            config.indexer.min_spatial_resolution(1 * ARCMIN);
            config.partition.mjd_start = 0;
            config.partition.mjd_stop = 100000;
            config.partition.size = 50000;

            sbs.db()->setup_tables(config);
        }

        void AddData()
        {
            sbs.reindex_database_terms(config.indexer);
            sbs.add_observations(observations);
            sbsdb::add::moving_target(sbs.db(), encke);
            sbsdb::add::observatory(sbs.db(), ztf);
            sbsdb::add::observatory(sbs.db(), rubin);
            sbsdb::add::observatory(sbs.db(), ldt);
        }

        Date setup_time;
        sbsdb::Configuration config;
        SBSearch<sbsdb::Postgresql> sbs{"postgres:///sbsearch_test", {.log_level = LogLevel::DEBUG}};
        Observations observations{{Observation("test source", "I41", "a", 59252.01, 59252.019, "1:3, 2:3, 2:4, 1:4"),
                                   Observation("test source", "I41", "b", 59252.02, 59252.029, "2:3, 3:3, 3:4, 2:4")}};
        sbsearch::MovingTarget encke{"2P"};
        const sbsearch::Observatory ztf{243.14022, 0.836325, +0.546877, "I41"};
        const sbsearch::Observatory rubin{289.25058, 0.864981, -0.500958, "X05"};
        const sbsearch::Observatory ldt{248.57749, 0.822887, +0.566916, "G37"};
    };

    TEST_F(SBSearchTest, Reindex)
    {
        auto options(sbs.indexer_options());
        options.max_spatial_resolution(1 * DEG);
        options.min_spatial_resolution(10 * ARCMIN);
        sbs.reindex_database_terms(options);

        for (int i = 0; i < 2; i++)
        {
            auto obs = sbsdb::get::observations(sbs.db(), {i + 1})[0];

            // cells should be different
            EXPECT_NE(observations[i].terms(), obs.terms());

            // center should be the same
            EXPECT_EQ(observations[i].center(), obs.center());
        }
    }

    TEST(SBSearchTests, Options)
    {
        SearchOptions options;
        options.mjd_start = 1;
        options.mjd_stop = 2;
        EXPECT_NO_THROW(options.validate());

        options.mjd_start = 2;
        options.mjd_stop = 1;
        EXPECT_THROW(options.validate(), SBSException);

        options.mjd_start = 1;
        options.mjd_stop = 2;
        EXPECT_NO_THROW(options.validate());
    }

    TEST_F(SBSearchTest, AddObservations)
    {
        // verify that the indices were added and mjd_added was set

        // Checked the center positions with python.  There is no guarantee that
        // the cells will be the same in different versions of s2
        /*
        >>> import pywraps2 as s2
        >>> from astropy.coordinates import SkyCoord
        >>> indexer = s2.S2RegionTermIndexer()
        >>> indexer.set_min_level(30)
        >>> indexer.set_max_level(30)
        >>> c = SkyCoord([1, 2, 2, 1], [3, 3, 4, 4], unit="deg")
        >>> c = SkyCoord(c.cartesian.x.mean(), c.cartesian.y.mean(), c.cartesian.z.mean(), representation_type="cartesian").spherical
        >>> c.lat
        <Latitude 3.50013294 deg>
        >>> c.lon
        <Longitude 1.5 deg>
        >>> point = s2.S2LatLng.FromDegrees(c.lat.deg, c.lon.deg).ToPoint()
        >>> indexer.GetIndexTerms(point, "")
        ('101be98a94063031',)
        >>> c = SkyCoord([2, 3, 3, 2], [3, 3, 4, 4], unit="deg")
        >>> c = SkyCoord(c.cartesian.x.mean(), c.cartesian.y.mean(), c.cartesian.z.mean(), representation_type="cartesian").spherical>>> c.lat
        <Latitude 3.50013294 deg>
        >>> c.lon
        <Longitude 2.5 deg>
        >>> point = s2.S2LatLng.FromDegrees(c.lat.deg, c.lon.deg).ToPoint()
        >>> indexer.GetIndexTerms(point, "")
        ('1010a6d587f7a239',)
        */

        Observations observations = sbsdb::get::observations(sbs.db(), {1, 2});
        EXPECT_EQ(observations[0].terms(), vector<string>({"$10195", "10195", "10194", "1019", "101c", "101", "104", "$10197", "10197", "$10199", "10199", "1019c", "$101b", "101b", "$101c1", "101c1", "101c4", "101d", "$101c7", "101c7", "$101c9", "101c9", "101cc", "$101eb", "101eb", "101ec", "101f"}));
        EXPECT_EQ(observations[0].center(), "101be98a94063031");

        EXPECT_EQ(observations[1].terms(), vector<string>({"$10104", "10104", "1011", "1014", "101", "104", "$1010c", "1010c", "$10173", "10173", "10174", "1017", "$10175", "10175", "$1019c", "1019c", "1019", "101c", "$101a4", "101a4", "101b", "$101a9", "101a9", "101ac", "$101af4", "101af4", "101af"}));
        EXPECT_EQ(observations[1].center(), "1010a6d587f7a239");

        EXPECT_TRUE(std::fabs(observations[0].mjd_added() - setup_time.mjd()) < 10. / 86400.);
        EXPECT_TRUE(std::fabs(observations[1].mjd_added() - setup_time.mjd()) < 10. / 86400.);
    }

    TEST_F(SBSearchTest, AddManyObservations)
    {
        Observations observations_;
        for (int i = 0; i < 200; i++)
        {
            observations_.data.emplace_back("test insert many",
                                            "I41",
                                            std::to_string(i),
                                            59252 + i * 0.01,
                                            59252 + i * 0.01 + 0.009,
                                            "1:3, 2:3, 2:4, 1:4");
            observations_[i].meta("{airmass=" + std::to_string(1 + 0.002 * i) + "}");
        }
        Date now = Date::now();
        sbs.add_observations(observations_);

        Observations result = sbsdb::get::observations(sbs.db(), observations_.observation_ids());
        EXPECT_EQ(observations_.size(), result.size());
        for (int i = 0; i < 200; i++)
        {
            // equality (==) tests:
            // - source
            // - observatory
            // - product_id
            // - mjd_start
            // - mjd_stop
            // - fov (via is_same_fov)
            // - meta
            EXPECT_EQ(result[i], observations_[i]);
            // check mjd_added
            EXPECT_TRUE(std::fabs(result[i].mjd_added() - now.mjd()) < 10.0 / 86400);

            // check that cells and center were set
            EXPECT_FALSE(result[i].terms().empty());
            EXPECT_TRUE(result[i].center().has_value());
        }
    }

    TEST_F(SBSearchTest, UpdateObservations)
    {
        Observations observations = sbsdb::get::observations(sbs.db(), {1, 2});

        // save cells
        auto terms0 = observations[0].terms();
        auto terms1 = observations[1].terms();
        auto center0 = observations[0].center();
        auto center1 = observations[1].center();

        // swap fovs
        const string fov0(observations[0].fov());
        observations[0].fov(observations[1].fov());
        observations[0].terms(Observation::Terms{});
        observations[0].center({});

        observations[1].fov(fov0);
        observations[1].terms(Observation::Terms{});
        observations[1].center({});

        sbs.index_observations(observations);
        sbsdb::update::observations(sbs.db(), observations);

        EXPECT_EQ(observations[0].terms(), terms1);
        EXPECT_EQ(observations[0].center(), center1);
        EXPECT_EQ(observations[1].terms(), terms0);
        EXPECT_EQ(observations[1].center(), center0);
    }

    TEST_F(SBSearchTest, SearchObservationsByPoint)
    {
        S2Point point;
        Observations matches;
        point = S2LatLng::FromDegrees(3.5, 1.5).ToPoint();
        {
            SCOPED_TRACE("Point is observed");
            matches = sbs.search_observations(point);
            EXPECT_EQ(matches.size(), 1);
        }

        {
            SCOPED_TRACE("Point is also within a time period");
            matches = sbs.search_observations(point, {.mjd_start = 59252, .mjd_stop = 59252.021});
            EXPECT_EQ(matches.size(), 1);
        }

        {
            SCOPED_TRACE("Point is observed, but not within the time period");
            matches = sbs.search_observations(point, {.mjd_start = 59252.02});
            EXPECT_EQ(matches.size(), 0);
            matches = sbs.search_observations(point, {.mjd_stop = 59252});
            EXPECT_EQ(matches.size(), 0);
        }

        point = S2LatLng::FromDegrees(4.001, 1.5).ToPoint();
        {
            SCOPED_TRACE("Point is never observed");
            matches = sbs.search_observations(point);
            EXPECT_EQ(matches.size(), 0);
        }

        {
            SCOPED_TRACE("Invalid time range");
            EXPECT_THROW(sbs.search_observations(point, {.mjd_start = 59252.01, .mjd_stop = 59252.00}), std::runtime_error);
        }
    }

    TEST_F(SBSearchTest, SearchObservationsByPolygon)
    {
        S2Polygon polygon;
        Observations matches;

        // does not overlap in space
        make_polygon(make_vertices("0:0, 0:1, 1:1"), polygon);
        matches = sbs.search_observations(polygon);
        EXPECT_EQ(matches.size(), 0);

        // but overlaps if padding is given
        matches = sbs.search_observations(polygon, {.padding = 130});
        EXPECT_EQ(matches.size(), 1);

        // does not overlap in space or time
        make_polygon(make_vertices("0:0, 0:1, 1:1"), polygon);
        matches = sbs.search_observations(polygon, {.mjd_start = 59252.03, .mjd_stop = 59252.035});
        EXPECT_EQ(matches.size(), 0);

        // overlaps one observation in space
        make_polygon(make_vertices("1:2, 1.5:3.5, 2:2"), polygon);
        matches = sbs.search_observations(polygon);
        EXPECT_EQ(matches.size(), 1);

        // overlaps one observation in space, but not time
        make_polygon(make_vertices("1:2, 1.5:3.5, 2:2"), polygon);
        matches = sbs.search_observations(polygon, {.mjd_start = 59252.025, .mjd_stop = 59252.035});
        EXPECT_EQ(matches.size(), 0);

        // overlaps one observation in space and time
        make_polygon(make_vertices("1:2, 1.5:3.5, 2:2"), polygon);
        matches = sbs.search_observations(polygon, {.mjd_start = 59252.01, .mjd_stop = 59252.022});
        EXPECT_EQ(matches.size(), 1);

        // overlaps two observations in space
        make_polygon(make_vertices("1.5:3, 2.5:3, 2:4"), polygon);
        matches = sbs.search_observations(polygon);
        EXPECT_EQ(matches.size(), 2);

        // overlaps two observations in space, but not time
        make_polygon(make_vertices("1.5:3, 2.5:3, 2:4"), polygon);
        matches = sbs.search_observations(polygon, {.mjd_start = 59252.05, .mjd_stop = 59252.06});
        EXPECT_EQ(matches.size(), 0);

        // overlaps two observations in space, but only one in time
        make_polygon(make_vertices("1.5:3, 2.5:3, 2:4"), polygon);
        matches = sbs.search_observations(polygon, {.mjd_start = 59252.01, .mjd_stop = 59252.015});
        EXPECT_EQ(matches.size(), 1);

        // overlaps two observations in space, and time
        make_polygon(make_vertices("1.5:3, 2.5:3, 2:4"), polygon);
        matches = sbs.search_observations(polygon, {.mjd_start = 59252.01, .mjd_stop = 59252.042});
        EXPECT_EQ(matches.size(), 2);

        // invalid time range
        EXPECT_THROW(sbs.search_observations(polygon, {.mjd_start = 59252.01, .mjd_stop = 59252.00}), std::runtime_error);
    }

    TEST_F(SBSearchTest, SearchObservationsByEphemeris)
    {
        // search observations using ephemerides
        Logger::debug() << "\n    Test 1: matches space, but not time" << endl;
        Ephemeris eph(encke, {{59253.01, 10.01, 0.0, 3.5, 9000, 90, 0, 0, 0, 1, 1, 0},
                              {59253.02, 10.02, 1.5, 3.5, 6000, 90, 0, 0, 0, 1, 1, 0},
                              {59253.03, 10.03, 2.5, 3.5, 6000, 90, 0, 0, 0, 1, 1, 0},
                              {59253.04, 10.04, 3.5, 3.5, 6000, 90, 0, 0, 0, 1, 1, 0}});

        Founds found = sbs.search_observations(eph);
        EXPECT_EQ(found.size(), 0);

        Logger::debug() << "\n    Test 2: matches space and time" << endl;
        eph = Ephemeris(encke, {{59252.01, 10.01, 0.0, 3.5, 9000, 90, 0, 0, 0, 1, 1, 0},
                                {59252.02, 10.02, 1.5, 3.5, 6000, 90, 0, 0, 0, 1, 1, 0},
                                {59252.03, 10.03, 2.5, 3.5, 6000, 90, 0, 0, 0, 1, 1, 0},
                                {59252.04, 10.04, 3.5, 3.5, 6000, 90, 0, 0, 0, 1, 1, 0}});

        found = sbs.search_observations(eph);
        EXPECT_EQ(found.size(), 2);

        Logger::debug() << "\n    Add a new data source and limit search by source" << endl;
        Observations new_observations({Observation("another test source", "G37", "c", 59252.01, 59252.019, "1:3, 2:3, 2:4, 1:4"),
                                       Observation("another test source", "G37", "d", 59252.02, 59252.029, "2:3, 3:3, 3:4, 2:4")});
        sbs.add_observations(new_observations);
        found = sbs.search_observations(eph);
        EXPECT_EQ(found.size(), 4);

        found = sbs.search_observations(eph, {.source = "test source"});
        EXPECT_EQ(found.size(), 2);

        found = sbs.search_observations(eph, {.source = "another test source"});
        EXPECT_EQ(found.size(), 2);

        Logger::debug() << "\n    Add a new data source and limit search by source and time" << endl;
        found = sbs.search_observations(eph, {.mjd_start = 59252.02, .source = "another test source"});
        EXPECT_EQ(found.size(), 1);

        Logger::debug() << "\n    Search with parallax" << endl;
        // New observation immediately to the north of previous data
        new_observations = Observations({Observation("another test source", "X05", "e", 59252.01, 59252.019, "1:4, 2:4, 2:5, 1:5")});
        sbs.add_observations(new_observations);
        // this ephemeris is just a few arcsec into the southern FOVs
        eph = Ephemeris(encke, {{59252.01, 10.01, 0.0, 4 - 3.0 / 3600, 9000, 90, 0, 0, 0, 1, 1, 0},
                                {59252.02, 10.02, 1.5, 4 - 3.0 / 3600, 6000, 90, 0, 0, 0, 1, 1, 0},
                                {59252.03, 10.03, 2.5, 4 - 3.0 / 3600, 6000, 90, 0, 0, 0, 1, 1, 0},
                                {59252.04, 10.04, 3.5, 4 - 3.0 / 3600, 6000, 90, 0, 0, 0, 1, 1, 0}});

        Logger::debug() << "\n    Nominal geocentric search: expect just the southern FOVs" << endl;
        found = sbs.search_observations(eph);
        EXPECT_EQ(found.size(), 4);
        auto contains_X05 = [](const Found &f)
        { return f.observation.observatory() == "X05"; };
        EXPECT_EQ(std::count_if(found.begin(), found.end(), contains_X05), 0);

        Logger::debug() << "\n    Add parallax: expect detection in all FOVs" << endl;
        found = sbs.search_observations(eph, {.parallax = true});
        EXPECT_EQ(found.size(), 5);
        EXPECT_EQ(std::count_if(found.begin(), found.end(), contains_X05), 1);
    }

    TEST_F(SBSearchTest, SaveQueryInfo)
    {
        Ephemeris eph(encke, {{59252.01, 10.01, 1, 3.5, 9000, 90, 0, 0, 0, 1, 1, 0},
                              {59252.02, 10.02, 1.5, 3.5, 6000, 90, 0, 0, 0, 1, 1, 0},
                              {59252.03, 10.03, 1.99, 3.5, 6000, 90, 0, 0, 0, 1, 1, 0}});

        // check that info not saved
        Founds found = sbs.search_observations(eph, {.save_info = false});
        EXPECT_EQ(sbs.query_info().data.at_pointer("/observations/data").as_array().size(), 0);
        EXPECT_EQ(sbs.query_info().data.at_pointer("/observations/cells").as_object().size(), 0);
        EXPECT_EQ(sbs.query_info().data.at("matches").as_array().size(), 0);
        EXPECT_EQ(sbs.query_info().data.at_pointer("/ephemeris/polygons").as_array().size(), 0);
        EXPECT_EQ(sbs.query_info().data.at_pointer("/ephemeris/segments").as_array().size(), 0);
        EXPECT_EQ(sbs.query_info().data.at_pointer("/ephemeris/cells").as_object().size(), 0);

        // check info saved
        found = sbs.search_observations(eph, {.save_info = true});
        EXPECT_EQ(sbs.query_info().data.at_pointer("/observations/data").as_array().size(), 2);
        EXPECT_EQ(sbs.query_info().data.at_pointer("/observations/cells").as_object().size(), 48);
        EXPECT_EQ(sbs.query_info().data.at("matches").as_array().size(), 1);
        EXPECT_EQ(sbs.query_info().data.at_pointer("/ephemeris/polygons").as_array().size(), 5);
        EXPECT_EQ(sbs.query_info().data.at_pointer("/ephemeris/segments").as_array().size(), 1);
        EXPECT_EQ(sbs.query_info().data.at_pointer("/ephemeris/cells").as_object().size(), 24);

        // verifies that info is reset
        found = sbs.search_observations(eph, {.save_info = false});
        EXPECT_EQ(sbs.query_info().data.at_pointer("/observations/data").as_array().size(), 0);
        EXPECT_EQ(sbs.query_info().data.at_pointer("/observations/cells").as_object().size(), 0);
        EXPECT_EQ(sbs.query_info().data.at("matches").as_array().size(), 0);
        EXPECT_EQ(sbs.query_info().data.at_pointer("/ephemeris/polygons").as_array().size(), 0);
        EXPECT_EQ(sbs.query_info().data.at_pointer("/ephemeris/segments").as_array().size(), 0);
        EXPECT_EQ(sbs.query_info().data.at_pointer("/ephemeris/cells").as_object().size(), 0);
    }
}
