#ifndef SBSDB_GET_H_
#define SBSDB_GET_H_

#include <cinttypes>
#include <optional>
#include <utility>
#include <vector>

// forward declarations
namespace sbsearch
{
    class Found;
    class Founds;
    class Indexer;
    class Observation;
    class Observatory;
    typedef std::map<std::string, Observatory> Observatories;
    class MovingTarget;
    namespace ephemeris
    {
        class Ephemeris;
    }
    namespace sbsdb
    {
        class Configuration;
    }
}

using sbsearch::ephemeris::Ephemeris;
using std::vector;

namespace sbsearch::sbsdb::get
{
    /**
     * @brief Get all moving targets in the database.
     *
     * @param db An sbsearch database instance.
     *
     * @return std::vector<MovingTarget>
     */
    template <typename DB>
    vector<MovingTarget> all_moving_targets(DB *db);

    /**
     * @brief Get all observatories in the database.
     *
     * @param db An sbsearch database instance.
     *
     * @return Observatories
     */
    template <typename DB>
    Observatories all_observatories(DB *db);

    /**
     * @brief Get FOVs for all observations.  Designed for reindexing.
     *
     * @param db An sbsearch database instance.
     *
     * @param offset The starting point of the query.
     *
     * @param limit The end point of the query.
     *
     * @return vector<std::pair<int64_t, string>> Observation ID and FOV pairs.
     */
    template <typename DB>
    vector<std::pair<int64_t, string>> all_observations_fov(DB *db,
                                                            const int limit,
                                                            const int64_t offset);

    /**
     * @brief Get a moving target's ephemeris from the database.
     *
     * @param db An sbsearch database instance.
     *
     * @param target The moving target.
     *
     * @param mjd_start The start date to search, optional.
     *
     * @param mjd_stop The stop date to search, optional.
     *
     * @return Ephemeris
     */
    template <typename DB>
    Ephemeris ephemeris(DB *db,
                        const MovingTarget &target,
                        const double mjd_start = 0,
                        const double mjd_stop = 100'000);

    /**
     * @brief Get the date range for a target's ephemeris.
     *
     * @param db An sbsearch database instance.
     *
     * @param target The moving target to consider.
     *
     * @return std::pair<optional<double>, optional<double>> The date range as a
     *                                                       pair of modified
     *                                                       Julian dates.
     */
    template <typename DB>
    std::pair<optional<double>, optional<double>>
    ephemeris_date_range(DB *db, const MovingTarget &target);

    /**
     * @brief Get found object data for any target.
     *
     * @param db An sbsearch database instance.
     *
     * @param mjd_start The start date to search, optional.
     *
     * @param mjd_stop The stop date to search, optional.
     *
     * @return Founds
     */
    template <typename DB>
    Founds found(DB *db,
                 const double mjd_start = 0,
                 const double mjd_stop = 100'000);

    /**
     * @brief Get found object data.
     *
     * @param db An sbsearch database instance.
     *
     * @param observation Get found observations for this target.
     *
     * @return Founds
     */
    template <typename DB>
    Founds found(DB *db,
                 const MovingTarget &target,
                 const double mjd_start = 0,
                 const double mjd_stop = 100'000);

    /**
     * @brief Get found object data.
     *
     * @param db An sbsearch database instance.
     *
     * @param observation Get found targets for this observation.
     *
     * @return Founds
     */
    template <typename DB>
    Founds found(DB *db, const Observation &observation);

    /**
     * @brief Get the configuration values from the database.
     *
     * @param db An sbsearch database instance.
     *
     * @return Configuration
     */
    template <typename DB>
    Configuration configuration(DB *db);

    /**
     * @brief Get a moving target by unique moving target ID.
     *
     * @param db An sbsearch database instance.
     *
     * @param moving_target_id The moving target ID.
     *
     * @return MovingTarget
     */
    template <typename DB>
    MovingTarget moving_target(DB *db, const int64_t moving_target_id);

    /**
     * @brief Get a moving target by name and small body status.
     *
     * @param db An sbsearch database instance.
     *
     * @param name The target name to search for.
     *
     * @param small_body `true` if the target is a small solar system object.
     *
     * @return MovingTarget The target found in the database, or a new object.
     */
    template <typename DB>
    MovingTarget moving_target(DB *db, string_view name, const bool small_body = true);

    /**
     * @brief Get the date range for the observations table.
     *
     * @param db An sbsearch database instance.
     *
     * @param source Optionally limit the range to this data source.
     *
     * @return std::pair<optional<double>, optional<double>> The date range as a
     *                                                       pair of modified
     *                                                       Julian dates.
     */
    template <typename DB>
    std::pair<optional<double>, optional<double>>
    observations_date_range(DB *db, const optional<string> &source = {});

    /**
     * @brief Get a set of observations based on observation IDs.
     *
     * @param db An sbsearch database instance.
     *
     * @param observation_ids The IDs to get.
     *
     * @return Observations
     *
     * Raises ObservationError if the number of observations returned does not
     * match the length of the vector.
     */
    template <typename DB>
    Observations observations(DB *db, const vector<optional<int64_t>> &observation_ids);

    /**
     * @brief Get an observatory by name from the database.
     *
     * @param db An sbsearch database instance.
     *
     * @param name The observatory name.
     *
     * @return Observatory
     *
     * Raises ObservatoryError if the name is not in the database.
     */
    template <typename DB>
    Observatory observatory(DB *db, string_view name);

    /**
     * @brief Get a list of all sources.
     *
     * @param db An sbsearch database instance.
     *
     * @param name The observatory name.
     *
     * @return Observatory
     *
     * Raises ObservatoryError if the name is not in the database.
     */
    template <typename DB>
    vector<string> sources(DB *db);
}

#endif // SBSDB_GET_H_
