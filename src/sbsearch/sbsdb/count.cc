#include <string>

#include "sbsearch/moving_target.h"
#include "sbsearch/sbsdb/count.h"
#include "sbsearch/sbsdb/postgresql.h"

using std::string;

namespace sbsearch::sbsdb::count
{
    template <typename DB>
    int64_t ephemeris(DB *db, const MovingTarget &target, const double mjd_start, const double mjd_stop)
    {
        if (!target.moving_target_id())
            return 0;

        return db->template get_one<int64_t>(
            "SELECT COUNT(*) FROM ephemerides WHERE moving_target_id=$1 AND mjd >= $2 AND mjd <= $3",
            target.moving_target_id().value(),
            mjd_start,
            mjd_stop);
    }

    template <typename DB>
    int64_t observations(DB *db,
                         const double mjd_start,
                         const double mjd_stop,
                         const bool fast)
    {
        string statement;
        if (fast)
            statement = "SELECT COUNT(mjd_start) FROM observations WHERE mjd_start >= $1 and mjd_start <= $2";
        else
            statement = "SELECT COUNT(*) FROM observations WHERE mjd_start >= $1 and mjd_stop <= $2";

        return db->template get_one<int64_t>(statement, mjd_start, mjd_stop);
    };

    template <typename DB>
    int64_t observations(DB *db,
                         string_view source,
                         const double mjd_start,
                         const double mjd_stop,
                         const bool fast)
    {
        string statement;
        if (fast)
            statement = "SELECT COUNT(mjd_start) FROM observations WHERE source = $1 AND mjd_start >= $2 AND mjd_start <= $3";
        else
            statement = "SELECT COUNT(*) FROM observations WHERE source = $1 AND mjd_start >= $2 AND mjd_stop <= $3";

        return db->template get_one<int64_t>(statement, source, mjd_start, mjd_stop);
    };

    // /** Postgresql specializations follow */

    // template <>
    // int64_t observations(Postgresql *db,
    //                      const double mjd_start,
    //                      const double mjd_stop,
    //                      const bool fast)
    // {
    //     const string target = fast ? "mjd_start" : "*";
    //     return db->get_one<int64_t>(
    //         "SELECT COUNT(" + target + ") FROM observations WHERE mjd_range <@ numrange($1, $2, '[]')",
    //         mjd_start,
    //         mjd_stop);
    // }

    // template <>
    // int64_t observations(Postgresql *db,
    //                      string_view source,
    //                      const double mjd_start,
    //                      const double mjd_stop,
    //                      const bool fast)
    // {
    //     const string target = fast ? "mjd_start" : "*";
    //     return db->get_one<int64_t>(
    //         "SELECT COUNT(" + target + ") FROM observations WHERE source = $1 AND mjd_range <@ numrange($2, $3, '[]')",
    //         source,
    //         mjd_start,
    //         mjd_stop);
    // };

    template int64_t ephemeris(Postgresql *, const MovingTarget &, const double, const double);
    template int64_t observations(Postgresql *, const double, const double, const bool);
    template int64_t observations(Postgresql *, string_view source const double, const double, const bool);
}