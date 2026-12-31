#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#include <pqxx/pqxx>

#include "sbsearch/config.h"
#include "sbsearch/exceptions.h"
#include "sbsearch/expects.h"
#include "sbsearch/logging.h"
#include "sbsearch/observation.h"
#include "sbsearch/observatory.h"
#include "sbsearch/ephemeris/ephemeris.h"
#include "sbsearch/sbsdb/configuration.h"
#include "sbsearch/sbsdb/postgresql.h"
#include "sbsearch/util/string.h"

using std::endl;
using std::map;
using std::string;
using std::string_view;
using namespace std::literals::string_view_literals;

namespace sbsearch::sbsdb
{
    bool Postgresql::begin()
    {
        if (in_transaction_)
            return false;

        execute("BEGIN");
        in_transaction_ = true;
        return true;
    }

    void Postgresql::rollback()
    {
        if (!in_transaction_)
            return;

        execute("ROLLBACK");
        in_transaction_ = false;
    }

    void Postgresql::commit()
    {
        if (!in_transaction_)
            return;

        execute("COMMIT");
        in_transaction_ = false;
    }

    template <>
    bool Postgresql::row_as(const pqxx::row &row, const int i)
    {
        return row[i].as<bool>();
    }

    template <>
    int Postgresql::row_as(const pqxx::row &row, const int i)
    {
        return row[i].as<int>();
    }

    template <>
    int64_t Postgresql::row_as(const pqxx::row &row, const int i)
    {
        return row[i].as<int64_t>();
    }

    template <>
    double Postgresql::row_as(const pqxx::row &row, const int i)
    {
        return row[i].as<double>();
    }

    template <>
    string Postgresql::row_as(const pqxx::row &row, const int i)
    {
        return row[i].as<string>();
    }

    template <>
    optional<int> Postgresql::row_as(const pqxx::row &row, const int i)
    {
        if (row[i].is_null())
            return {};

        return {row[i].as<int>()};
    }

    template <>
    optional<int64_t> Postgresql::row_as(const pqxx::row &row, const int i)
    {
        if (row[i].is_null())
            return {};

        return {row[i].as<int64_t>()};
    }

    template <>
    optional<double> Postgresql::row_as(const pqxx::row &row, const int i)
    {
        if (row[i].is_null())
            return {};

        return {row[i].as<double>()};
    }

    template <>
    optional<string> Postgresql::row_as(const pqxx::row &row, const int i)
    {
        if (row[i].is_null())
            return {};

        return {row[i].as<string>()};
    }

    template <>
    Ephemeris::Point Postgresql::row_as(const pqxx::row &row, const int i)
    {
        Ephemeris::Point d;
        d.mjd = row[row.column_number("mjd")].as<double>();
        d.tmtp = row[row.column_number("tmtp")].as<double>();
        d.ra = row[row.column_number("ra")].as<double>();
        d.dec = row[row.column_number("dec")].as<double>();
        d.mu = row[row.column_number("mu")].as<double>();
        d.mu_theta = row[row.column_number("mu_theta")].as<double>();
        d.unc_a = row[row.column_number("unc_a")].as<double>();
        d.unc_b = row[row.column_number("unc_b")].as<double>();
        d.unc_theta = row[row.column_number("unc_theta")].as<double>();
        d.rh = row[row.column_number("rh")].as<double>();
        d.delta = row[row.column_number("delta")].as<double>();
        d.phase = row[row.column_number("phase")].as<double>();
        d.selong = row[row.column_number("selong")].as<double>();
        d.true_anomaly = row[row.column_number("true_anomaly")].as<double>();
        d.sangle = row[row.column_number("sangle")].as<double>();
        d.vangle = row[row.column_number("vangle")].as<double>();
        d.vmag = row[row.column_number("vmag")].as<double>();
        return d;
    }

    template <>
    Found::DBModel Postgresql::row_as(const pqxx::row &row, const int i)
    {
        Found::DBModel model;
        model.found_id = row[row.column_number("found_id")].as<int64_t>();
        model.observation_id = row[row.column_number("observation_id")].as<int64_t>();
        model.moving_target_id = row[row.column_number("moving_target_id")].as<int64_t>();
        model.mjd = row[row.column_number("mjd")].as<double>();
        model.tmtp = row[row.column_number("tmtp")].as<double>();
        model.ra = row[row.column_number("ra")].as<double>();
        model.dec = row[row.column_number("dec")].as<double>();
        model.mu = row[row.column_number("mu")].as<double>();
        model.mu_theta = row[row.column_number("mu_theta")].as<double>();
        model.unc_a = row[row.column_number("unc_a")].as<double>();
        model.unc_b = row[row.column_number("unc_b")].as<double>();
        model.unc_theta = row[row.column_number("unc_theta")].as<double>();
        model.rh = row[row.column_number("rh")].as<double>();
        model.delta = row[row.column_number("delta")].as<double>();
        model.phase = row[row.column_number("phase")].as<double>();
        model.selong = row[row.column_number("selong")].as<double>();
        model.true_anomaly = row[row.column_number("true_anomaly")].as<double>();
        model.sangle = row[row.column_number("sangle")].as<double>();
        model.vangle = row[row.column_number("vangle")].as<double>();
        model.vmag = row[row.column_number("vmag")].as<double>();
        model.mjd_added = row[row.column_number("mjd_added")].as<double>();
        return model;
    }

    template <>
    MovingTarget::DBModel Postgresql::row_as(const pqxx::row &row, const int i)
    {
        MovingTarget::DBModel model;
        model.moving_targets_row_id = row[row.column_number("moving_targets_row_id")].as<int64_t>();
        model.moving_target_id = row[row.column_number("moving_target_id")].as<int64_t>();
        model.name = row[row.column_number("name")].as<string>();
        model.small_body = row[row.column_number("small_body")].as<bool>();
        model.primary_id = row[row.column_number("primary_id")].as<bool>();
        return model;
    }

    template <>
    Observation Postgresql::row_as(const pqxx::row &row, const int i)
    {
        const int64_t observation_id = row[row.column_number("observation_id")].as<int64_t>();
        const string source = row[row.column_number("source")].as<string>();
        const string observatory = row[row.column_number("observatory")].as<string>();
        const string product_id = row[row.column_number("product_id")].as<string>();
        const double mjd_start = row[row.column_number("mjd_start")].as<double>();
        const double mjd_stop = row[row.column_number("mjd_stop")].as<double>();
        const string fov = row[row.column_number("fov")].as<string>();
        const string center = row[row.column_number("center")].as<string>();
        const optional<string> meta = row[row.column_number("meta")].as<optional<string>>();
        const double mjd_added = row[row.column_number("mjd_added")].as<double>();

        // terms is optional
        vector<string> terms;
        try
        {
            int i = row.column_number("terms");
            auto parsed = row[i].as_array();

            std::pair<pqxx::array_parser::juncture, string> next;
            do
            {
                next = parsed.get_next();
                if (next.first == pqxx::array_parser::juncture::string_value)
                    terms.push_back(next.second);
            } while (next.first != pqxx::array_parser::juncture::done);
        }
        catch (pqxx::argument_error &e)
        {
        }

        return {
            source,
            observatory,
            product_id,
            mjd_start,
            mjd_stop,
            fov,
            terms,
            observation_id,
            center,
            meta,
            mjd_added,
        };
    }

    template <>
    Observatory Postgresql::row_as(const pqxx::row &row, const int i)
    {
        const string name = row[row.column_number("name")].as<string>();
        const double longitude = row[row.column_number("longitude")].as<double>();
        const double rho_cos_phi = row[row.column_number("rho_cos_phi")].as<double>();
        const double rho_sin_phi = row[row.column_number("rho_sin_phi")].as<double>();

        return {longitude, rho_cos_phi, rho_sin_phi, name};
    }

    vector<Observation> Postgresql::get_all_observations(string_view table)
    {
        const int count = get_one<int>("SELECT COUNT(*) FROM " + work_.quote_name(table));
        if (count == 0)
            return {};

        vector<Observation> observations;
        observations.reserve(count);

        auto stream = work_.stream<string, string, string, double, double, string, vector<string>, int64_t, string, optional<string>, double>(
            "SELECT DISTINCT ON (observation_id) source,observatory,product_id,mjd_start,mjd_stop,"
            "fov,terms,observation_id,center,meta,mjd_added FROM " +
            work_.quote_name(table));

        for (auto row : stream)
            std::apply([&](auto... args)
                       { observations.emplace_back(args...); }, row);

        return observations;
    }

    void Postgresql::insert_ephemeris(const Ephemeris &ephemeris)
    {
        auto insert = pqxx::stream_to::table(
            work_,
            {"ephemerides"},
            {"moving_target_id", "mjd", "tmtp", "ra", "dec",
             "mu", "mu_theta", "unc_a", "unc_b", "unc_theta",
             "rh", "delta", "phase", "selong", "true_anomaly",
             "sangle", "vangle", "vmag", "mjd_added"});

        for (auto const &row : ephemeris.data())
        {
            insert.write_values(ephemeris.target().moving_target_id(),
                                row.mjd, row.tmtp, row.ra, row.dec,
                                row.mu, row.mu_theta, row.unc_a, row.unc_b, row.unc_theta,
                                row.rh, row.delta, row.phase, row.selong, row.true_anomaly,
                                row.sangle, row.vangle, row.vmag, Date::now().mjd());
        }
        insert.complete();
    }

    size_t Postgresql::insert_many_observations(Observations &observations)
    {
        // insert into a temporary table, then we insert those results into
        // the observation table, returning the new observation_ids.
        execute("CREATE TEMPORARY TABLE insert_observations (LIKE observations)");
        execute("ALTER TABLE insert_observations DROP COLUMN observation_id");

        auto insert = pqxx::stream_to::table(
            work_,
            {"insert_observations"},
            {"source", "observatory", "product_id", "mjd_start", "mjd_stop",
             "fov", "terms", "center", "meta", "mjd_added"});

        string terms, range;
        for (auto const &obs : observations)
        {
            terms = "{" + util::join(obs.terms(), ",") + "}";
            insert.write_values(obs.source(),
                                obs.observatory(),
                                obs.product_id(),
                                obs.mjd_start(),
                                obs.mjd_stop(),
                                obs.fov(),
                                terms,
                                obs.center(),
                                obs.meta(),
                                Date::now().mjd());
        }
        insert.complete();

        // update observations table, returning observation_id
        auto returning = work_.stream<string, int64_t>(
            R"(INSERT INTO observations (
                source,
                observatory,
                product_id,
                mjd_start,
                mjd_stop,
                fov,
                terms,
                center,
                meta,
                mjd_added
            )
            (SELECT
                source,
                observatory,
                product_id,
                mjd_start,
                mjd_stop,
                fov,
                terms,
                center,
                meta,
                mjd_added
            FROM
                insert_observations)
            RETURNING product_id, observation_id
            )");

        map<string, int64_t> observation_id;
        for (auto const &[pid, oid] : returning)
            observation_id[pid] = oid;

        for (auto &obs : observations)
            obs.observation_id(observation_id[string{obs.product_id()}]);

        execute("DROP TABLE insert_observations");

        return observation_id.size();
    }

    size_t Postgresql::update_many_observation_terms(const vector<int64_t> &observation_ids,
                                                     const vector<vector<string>> &observation_terms)
    {
        assert(observation_ids.size() == observation_terms.size());

        // insert into a temporary table, then we insert those results into
        // the observation table.
        execute("CREATE TEMPORARY TABLE update_observation_terms "
                "(observation_id INTEGER PRIMARY KEY,"
                "terms TEXT[] NOT NULL)");

        auto update = pqxx::stream_to::table(
            work_,
            {"update_observation_terms"},
            {"observation_id", "terms"});

        for (size_t i = 0; i < observation_ids.size(); i++)
        {
            string terms = "{" + util::join(observation_terms[i], ",") + "}";
            update.write_values(observation_ids[i], terms);
        }
        update.complete();

        // update observations table, returning observation_id
        execute("UPDATE observations AS a SET terms = b.terms "
                "FROM update_observation_terms AS b "
                "WHERE a.observation_id = b.observation_id");

        execute("DROP TABLE update_observation_terms");

        return observation_ids.size();
    }

    void Postgresql::setup_tables(const Configuration &config)
    {
        // Tables added to the schema should also be added to tables_exist()

        expects(config.indexer.verify(), DatabaseError("invalid indexer configuration"));
        expects(config.partition.verify(), DatabaseError("invalid partition configuration"));

        setup_configuration_table(config);
        setup_observations_table();
        setup_observations_partitions(config);
        create_observations_indices();
        setup_observatories_table();
        setup_ephemerides_table();
        setup_moving_targets_table();
        setup_ephemerides_table();
        setup_found_table();

        Logger::debug() << "Database tables are set." << endl;
    }

    void Postgresql::setup_configuration_table(const Configuration &config)
    {
        execute(R"(
            CREATE TABLE IF NOT EXISTS configuration (
              parameter VARCHAR(64) NOT NULL UNIQUE,
              value TEXT NOT NULL
            );
        )");
        string_view config_statement = "INSERT INTO configuration VALUES ($1, $2) ON CONFLICT DO NOTHING;"sv;
        execute(config_statement, "max_spatial_index_cells", config.indexer.max_spatial_index_cells());
        execute(config_statement, "max_spatial_level", config.indexer.max_spatial_level());
        execute(config_statement, "min_spatial_level", config.indexer.min_spatial_level());
        execute(config_statement, "partition_mjd_start", config.partition.mjd_start);
        execute(config_statement, "partition_mjd_stop", config.partition.mjd_stop);
        execute(config_statement, "partition_size", config.partition.size);
        execute(config_statement, "database version", SBSEARCH_DATABASE_VERSION);
    }

    void Postgresql::setup_observations_table()
    {
        execute(R"(
            DO $$
            BEGIN
              IF NOT EXISTS (SELECT 1 FROM pg_type WHERE typname = 'floatrange') THEN
                CREATE TYPE floatrange AS RANGE (
                  subtype = float8,
                  subtype_diff = float8mi
                );
              END IF;
            END$$;
        )");

        execute(R"(
            CREATE TABLE IF NOT EXISTS observations (
              observation_id INTEGER GENERATED BY DEFAULT AS IDENTITY,
              source TEXT NOT NULL,
              observatory VARCHAR(64) NOT NULL,
              product_id VARCHAR(128) NOT NULL,
              mjd_start DOUBLE PRECISION NOT NULL,
              mjd_stop DOUBLE PRECISION NOT NULL,
              fov VARCHAR(1024) NOT NULL,
              center VARCHAR(16) NOT NULL,
              terms TEXT[] NOT NULL,
              meta TEXT,
              mjd_added DOUBLE PRECISION NOT NULL,
              PRIMARY KEY (observation_id, mjd_start)
            ) PARTITION BY RANGE (mjd_start);

            CREATE TABLE IF NOT EXISTS observations_product_id_registry (
              product_id VARCHAR(128) UNIQUE NOT NULL
            );
            
            CREATE OR REPLACE FUNCTION observations_product_id_registry_maint()
            RETURNS trigger
            AS $$
            BEGIN
                IF TG_OP = 'INSERT' THEN
                    INSERT INTO observations_product_id_registry (product_id)
                    VALUES (NEW.product_id);
                    RETURN NEW;
            
                ELSIF TG_OP = 'UPDATE' THEN
                    IF NEW.product_id IS DISTINCT FROM OLD.product_id THEN
                        INSERT INTO observations_product_id_registry (product_id)
                        VALUES (NEW.product_id);
            
                        DELETE FROM observations_product_id_registry
                        WHERE product_id = OLD.product_id;
                    END IF;
                    RETURN NEW;
            
                ELSIF TG_OP = 'DELETE' THEN
                    DELETE FROM observations_product_id_registry
                    WHERE product_id = OLD.product_id;
                    RETURN OLD;
                END IF;
            
                RETURN NULL;
            END;
            $$ LANGUAGE plpgsql;
            
            CREATE OR REPLACE TRIGGER observations_product_id_registry_trigger
            BEFORE INSERT OR UPDATE OF product_id OR DELETE ON observations
            FOR EACH ROW
            EXECUTE FUNCTION observations_product_id_registry_maint();
        )");
    }

    void Postgresql::setup_observations_partitions(const Configuration &config)
    {
        for (unsigned int table_start = config.partition.mjd_start;
             table_start < config.partition.mjd_stop;
             table_start += config.partition.size)
        {
            unsigned int table_stop = table_start + config.partition.size;
            string name = ("observations_" + std::to_string(table_start) + "_" +
                           std::to_string(table_stop));
            execute("CREATE TABLE IF NOT EXISTS " + name + " PARTITION OF observations FOR VALUES FROM " +
                    "(" + std::to_string(table_start) + ") TO (" + std::to_string(table_stop) + ")");
        }
    }

    void Postgresql::setup_moving_targets_table()
    {
        execute(R"(
            CREATE TABLE IF NOT EXISTS moving_targets (
              moving_targets_row_id INTEGER PRIMARY KEY GENERATED BY DEFAULT AS IDENTITY,
              moving_target_id INTEGER NOT NULL,
              name VARCHAR(64) NOT NULL,
              small_body BOOLEAN NOT NULL,
              primary_id BOOLEAN NOT NULL
            );
            CREATE UNIQUE INDEX IF NOT EXISTS idx_moving_target_primary_id ON moving_targets(moving_target_id, primary_id) WHERE primary_id=TRUE;
            CREATE UNIQUE INDEX IF NOT EXISTS idx_moving_target_name_small_body ON moving_targets(name, small_body);
            CREATE INDEX IF NOT EXISTS idx_moving_target_moving_target_id ON moving_targets(moving_target_id);
        )");
    }

    void Postgresql::setup_observatories_table()
    {
        execute(R"(
            CREATE TABLE IF NOT EXISTS observatories (
              name VARCHAR(64) UNIQUE NOT NULL,
              longitude DOUBLE PRECISION NOT NULL,
              rho_cos_phi DOUBLE PRECISION NOT NULL,
              rho_sin_phi DOUBLE PRECISION NOT NULL
            );
        )");
    }

    void Postgresql::setup_ephemerides_table()
    {
        execute(R"(
            CREATE TABLE IF NOT EXISTS ephemerides (
              ephemeris_id INTEGER PRIMARY KEY GENERATED BY DEFAULT AS IDENTITY,
              moving_target_id INTEGER NOT NULL,
              mjd DOUBLE PRECISION NOT NULL,
              tmtp DOUBLE PRECISION NOT NULL,
              ra DOUBLE PRECISION NOT NULL,
              dec DOUBLE PRECISION NOT NULL,
              mu DOUBLE PRECISION NOT NULL,
              mu_theta DOUBLE PRECISION NOT NULL,
              unc_a DOUBLE PRECISION NOT NULL,
              unc_b DOUBLE PRECISION NOT NULL,
              unc_theta DOUBLE PRECISION NOT NULL,
              rh DOUBLE PRECISION NOT NULL,
              delta DOUBLE PRECISION NOT NULL,
              phase DOUBLE PRECISION NOT NULL,
              selong DOUBLE PRECISION NOT NULL,
              true_anomaly DOUBLE PRECISION NOT NULL,
              sangle DOUBLE PRECISION NOT NULL,
              vangle DOUBLE PRECISION NOT NULL,
              vmag DOUBLE PRECISION,
              mjd_added DOUBLE PRECISION NOT NULL
            );
            CREATE INDEX IF NOT EXISTS idx_ephemerides_moving_target_id ON ephemerides(moving_target_id);
        )");
    }

    void Postgresql::setup_found_table()
    {
        execute(R"(
            CREATE TABLE IF NOT EXISTS found (
              found_id INTEGER PRIMARY KEY GENERATED BY DEFAULT AS IDENTITY,
              observation_id INTEGER NOT NULL,
              moving_target_id INTEGER NOT NULL,
              mjd DOUBLE PRECISION NOT NULL,
              tmtp DOUBLE PRECISION NOT NULL,
              ra DOUBLE PRECISION NOT NULL,
              dec DOUBLE PRECISION NOT NULL,
              mu DOUBLE PRECISION NOT NULL,
              mu_theta DOUBLE PRECISION NOT NULL,
              unc_a DOUBLE PRECISION NOT NULL,
              unc_b DOUBLE PRECISION NOT NULL,
              unc_theta DOUBLE PRECISION NOT NULL,
              rh DOUBLE PRECISION NOT NULL,
              delta DOUBLE PRECISION NOT NULL,
              phase DOUBLE PRECISION NOT NULL,
              selong DOUBLE PRECISION NOT NULL,
              true_anomaly DOUBLE PRECISION NOT NULL,
              sangle DOUBLE PRECISION NOT NULL,
              vangle DOUBLE PRECISION NOT NULL,
              vmag DOUBLE PRECISION,
              mjd_added DOUBLE PRECISION NOT NULL
            );
            CREATE INDEX IF NOT EXISTS idx_found_observation_id ON found(observation_id);
            CREATE UNIQUE INDEX IF NOT EXISTS idx_found_moving_target_id ON found(moving_target_id, observation_id);
            )");
    }

    vector<string> Postgresql::list_observations_partitions()
    {
        return get_many<string>(R"(
            SELECT inhrelid::regclass
            FROM pg_inherits i
            JOIN pg_class c ON c.oid = i.inhrelid
            WHERE i.inhparent = 'observations'::regclass
        )");
    }

    map<string, bool> Postgresql::tables_exist()
    {
        map<string, bool> exists;
        const vector<string> tables = {
            "configuration",
            "observations",
            "observations_product_id_registry",
            "moving_targets",
            "observatories",
            "ephemerides",
            "found",
        };
        for (string table : tables)
        {
            exists[table] = get_one<bool>(R"(
                SELECT EXISTS (
                  SELECT FROM information_schema.tables 
                  WHERE table_schema = 'public' 
                  AND table_name = $1
                );)",
                                          table);
            if (!exists[table])
                Logger::warning() << table << "is missing" << endl;
        }
        return exists;
    }

    void Postgresql::drop_observations_indices()
    {
        Logger::info() << "Dropping observations indices." << endl;
        execute("DROP INDEX IF EXISTS idx_observations_terms;");
        execute("DROP INDEX IF EXISTS idx_observations_mjd_start;");
        execute("DROP INDEX IF EXISTS idx_observations_mjd_stop;");
        execute("DROP INDEX IF EXISTS idx_observations_mjd_range;");
        execute("DROP INDEX IF EXISTS idx_observations_source_mjd_start;");
        execute("DROP INDEX IF EXISTS idx_observations_source_mjd_stop;");
        execute("DROP INDEX IF EXISTS idx_observations_observatory;");
        execute("DROP INDEX IF EXISTS idx_observations_center;");
        Logger::info() << "Observations indices dropped." << endl;
    };

    void Postgresql::create_observations_indices()
    {
        Logger::info() << "Creating observations table indices..." << endl;

        execute("CREATE INDEX IF NOT EXISTS idx_observations_terms "
                "ON observations "
                "USING GIN (terms);");

        execute("CREATE INDEX IF NOT EXISTS idx_observations_mjd_start "
                "ON observations(mjd_start);");

        execute("CREATE INDEX IF NOT EXISTS idx_observations_mjd_stop "
                "ON observations(mjd_stop);");

        execute("CREATE INDEX IF NOT EXISTS idx_observations_mjd_range "
                "ON observations USING GIST (floatrange(mjd_start, mjd_stop, '[)'));");

        execute("CREATE INDEX IF NOT EXISTS idx_observations_source_mjd_start "
                "ON observations(source, mjd_start);");

        execute("CREATE INDEX IF NOT EXISTS idx_observations_observatory "
                "ON observations(observatory);");

        execute("CREATE INDEX IF NOT EXISTS idx_observations_center "
                "ON observations(center);");

        Logger::info() << "Created observations indices." << endl;

        // cluster each partition
        for (string partition : list_observations_partitions())
        {
            Logger::info() << "Clustering " << partition << "..." << endl;
            execute("CLUSTER " + partition + " USING " +
                    partition + "_center_idx;");
        }
        Logger::info() << "Partitions clustered." << endl;

        Logger::info() << "Analyzing observations..." << endl;
        execute("ANALYZE observations");
        Logger::info() << "Analyzed observations." << endl;
    };
};