#include <algorithm>
#include <iostream>
#include <utility>
#include <vector>
#include <boost/json.hpp>
#include <s2/s2cell_id.h>
#include <s2/s2cell.h>
#include <s2/s2latlng.h>
#include <s2/s2polygon.h>
#include <s2/s2point.h>

#include "sbsearch/config.h"
#include "sbsearch/found.h"
#include "sbsearch/json.h"
#include "sbsearch/query_info.h"
#include "sbsearch/observation.h"
#include "sbsearch/polygons.h"
#include "sbsearch/vertices.h"
#include "sbsearch/ephemeris/ephemeris.h"

using sbsearch::ephemeris::Ephemeris;
using std::set;
using std::string;
using std::vector;

namespace sbsearch
{
    QueryInfo::Polygon::Polygon(const vector<S2Point> &vertices)
    {
        assert(vertices.size() == 4);
        for (int i = 0; i < 4; i++)
        {
            const S2LatLng ll(vertices[i]);
            this->at(i) = {ll.lng().degrees(), ll.lat().degrees()};
        }
    }

    QueryInfo::Polygon::Polygon(const std::unique_ptr<S2Polygon> &polygon)
    {
        assert(polygon->loop(0)->num_vertices() == 4);

        vector<S2Point> vertices;
        for (int i = 0; i < 4; i++)
            vertices.emplace_back(polygon->loop(0)->vertex(i));

        *this = Polygon(vertices);
    }

    QueryInfo::Polygons::Polygons(const vector<string> &fovs)
    {
        for (auto const &fov : fovs)
            emplace_back(Polygon(make_vertices(fov)));
    }

    QueryInfo::QueryInfo()
    {
        using boost::json::array;
        using boost::json::object;
        data.emplace_object() = {
            {"ephemeris", {{"segments", array()}, {"polygons", array()}, {"cells", object()}}},
            {"observations", {{"data", array()}, {"cells", object()}}},
            {"matches", array()},
        };
    }

    void QueryInfo::approximate_matches(const Observations &observations)
    {
        using boost::json::value_from;

        std::lock_guard lock{access};

        for (auto const &observation : observations)
        {
            const optional<int64_t> obsid = observation.observation_id();
            if (!obsid)
                continue;

            data.at_pointer("/observations/data").as_array().push_back(value_from(observation));
            save_cells(observation.terms(), data.at_pointer("/observations/cells").as_object());
        }
    }

    void QueryInfo::matches(const Founds &founds)
    {
        std::lock_guard lock{access};

        for (auto const &found : founds)
        {
            auto const obsid = found.observation.observation_id();
            if (!obsid)
                continue;

            data.at("matches").as_array().emplace_back(obsid.value());
        }
    }

    void QueryInfo::ephemeris_segment(const Ephemeris &segment,
                                      const bool use_uncertainty,
                                      const double padding,
                                      const vector<string> &query_terms)
    {
        using boost::json::value_from;

        std::lock_guard lock{access};

        // save ephemeris data
        data.at("ephemeris").at("segments").as_array().emplace_back(value_from(segment));

        // save ephemeris polygons
        auto &polygons = data.at("ephemeris").at("polygons").as_array();
        for (auto const &polygon : make_polygons(segment, use_uncertainty, padding))
            polygons.emplace_back(value_from(Polygon(polygon)));

        // save cell polygons
        save_cells(query_terms, data.at_pointer("/ephemeris/cells").as_object());
    }

    void QueryInfo::save_cells(const vector<string> &terms, boost::json::object &dest)
    {
        using boost::json::value_from;

        for (auto const &term : terms)
        {
            if (dest.contains(term))
                continue;

            const int start = (term[0] == '$') ? 1 : 0;
            S2Cell cell(S2CellId::FromToken(term.substr(start)));

            vector<S2Point> vertices;
            for (int i = 0; i < 4; i++)
                vertices.emplace_back(S2LatLng(cell.GetVertex(i)).Normalized());

            dest[term] = value_from(Polygon(vertices));
        }
    }

    std::ostream &operator<<(std::ostream &os, const QueryInfo &info)
    {
        return os << info.data;
    }
}

namespace boost::json
{
    void tag_invoke(const value_from_tag &, value &jv, const sbsearch::QueryInfo::Polygon &polygon)
    {
        jv.emplace_array();
        for (int i = 0; i < 4; i++)
            jv.as_array().emplace_back(array{polygon[i][0], polygon[i][1]});
    }
}