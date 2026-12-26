#ifndef SBSDB_BIN_H_
#define SBSDB_BIN_H_

#include <map>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

using std::map;
using std::pair;
using std::string;
using std::string_view;
using std::vector;

namespace sbsearch::sbsdb::bin
{
    /**
     * @brief Calculate bin edges.
     *
     * @param start The first bin edge.
     *
     * @param stop The last bin edge.
     *
     * @param bins The number of bins.
     *
     * @return vector<double>
     */
    vector<double> bin_edges(const double mjd_start, const double mjd_stop, const int bins);

    /**
     * @brief Count observations within time bins.
     *
     * @param db The sbsearch database.
     *
     * @param mjd_start The start modified Julian date.
     *
     * @param mjd_stop The end modified Julian date.
     *
     * @param bins The number of bins.
     *
     * @return pair<vector<double>, vector<int>> Bin edges and count.  The count
     * has a size of bins + 2.  The first count is for everything less than the
     * first edge.  The last count is for everything greater than or equal to
     * the last edge.
     */
    template <typename DB>
    pair<vector<double>, vector<int>> observations_by_date(DB *db, const double mjd_start, const double mjd_stop, const int bins);

    /**
     * @brief Count observations within a time range for a single source.
     *
     * @param db The sbsearch database.
     *
     * @param source The name of the data source.
     *
     * @param mjd_start The start modified Julian date.
     *
     * @param mjd_stop The end modified Julian date.
     *
     * @param bins The number of bins.
     *
     * @return pair<vector<double>, vector<int>> Bin edges and count.  The count
     * has a size of bins + 2.  The first count is for everything less than the
     * first edge.  The last count is for everything greater than or equal to
     * the last edge.
     */
    template <typename DB>
    pair<vector<double>, vector<int>> observations_by_date(DB *db, string_view source, const double mjd_start, const double mjd_stop, const int bins);

    /**
     * @brief Count observations overlapping S2 cells in a given index level.
     *
     * @param db The sbsearch database.
     *
     * @param mjd_start The start modified Julian date.
     *
     * @param mjd_stop The end modified Julian date.
     *
     * @param level The S2 cell index level to bin over
     *
     * @return map<string, int> S2 cells and count.
     */
    template <typename DB>
    map<string, int> observations_by_s2level(DB *db, const double mjd_start, const double mjd_stop, const int level);
}

#endif // SBSDB_BIN_H_
