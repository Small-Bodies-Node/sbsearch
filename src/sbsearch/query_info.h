#ifndef QUERYINFO_H_
#define QUERYINFO_H_

#include <array>
#include <mutex>
#include <set>
#include <string>
#include <tuple>
#include <vector>
#include <boost/json.hpp>
#include <s2/s2polygon.h>
#include <s2/s2point.h>

#include "sbsearch/vertices.h"

// forward declarations
namespace sbsearch
{
    class Observation;
    class Observations;
    class Found;
    class Founds;
    namespace ephemeris
    {
        class Ephemeris;
    }
}

using sbsearch::ephemeris::Ephemeris;
using std::array;
using std::set;
using std::string;
using std::vector;

namespace sbsearch
{
    // Information that may be used to debug or visualize an SBSearch query.
    //
    // Let data be the JSON object, then:
    //
    // * data["observations"] : Observations returned from approximate search.
    //   * ["polygons"] : The observation fields of view, keyed by observation
    //     ID.
    //   * ["terms"] : The observation cells keyed by index term.
    //
    // * data["matches"] : Observation IDs that matched the query.
    //
    // * data["ephemeris"] : Target ephemeris data.
    //   * ["polygons"] : Array of ephemeris query areas.
    //   * ["segments"] : Array of ephemeris segments used in the search: ra,
    //     dec, unc a, unc b, unc theta (deg, deg, arcsec, arcsec, deg).
    //   * ["terms"] : Ephemeris cells keyed by query term.
    //
    // Polygons are (ra, dec) pairs in degrees, 0 to 360.
    class QueryInfo
    {
    public:
        typedef array<double, 2> Coordinates;

        struct Polygon : public array<Coordinates, 4>
        {
            Polygon(const vector<S2Point> &vertices);
            Polygon(const std::unique_ptr<S2Polygon> &polygon);
            Polygon(std::string_view fov) : Polygon(make_vertices(fov)) {};
        };

        struct Polygons : public vector<Polygon>
        {
            Polygons(const vector<string> &fovs);
        };

        QueryInfo();

        // Move assignment.  The access mutex is not moved.
        QueryInfo &operator=(QueryInfo &&other)
        {
            if (this != &other)
                this->data = std::move(other.data);

            return *this;
        }

        boost::json::value data;

        // Save observation polygons and terms to data["observations"].
        void approximate_matches(const Observations &observations);

        // Save found observation IDs to data["matches"].
        void matches(const Founds &founds);

        // Save ephemeris segment data to data["ephemeris"].
        void ephemeris_segment(const Ephemeris &ephemeris,
                               const bool use_uncertainty,
                               const double padding,
                               const vector<string> &query_terms);

    private:
        std::mutex access;

        // Save s2 cell data to dest.  This function does not lock access.
        void save_cells(const vector<string> &terms, boost::json::object &dest);
    };

    std::ostream &operator<<(std::ostream &os, const sbsearch::QueryInfo &info);
}

namespace boost::json
{
    /** QueryInfo::Polygon to JSON array. */
    void tag_invoke(const value_from_tag &, value &jv, const sbsearch::QueryInfo::Polygon &polygon);
}

#endif