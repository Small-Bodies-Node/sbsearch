#include <iostream>
#include <optional>
#include <string>
#include <tuple>
#include <vector>
#include <boost/json.hpp>

#include "sbsearch/config.h"
#include "sbsearch/date.h"
#include "sbsearch/exceptions.h"
#include "sbsearch/json.h"
#include "sbsearch/moving_target.h"
#include "sbsearch/util/spherical.h"
#include "sbsearch/table.h"
#include "sbsearch/units.h"
#include "sbsearch/vertices.h"
#include "sbsearch/ephemeris/ephemeris.h"
#include "sbsearch/util/math.h"

using namespace sbsearch::table;
namespace u = sbsearch::units;

using std::optional;
using std::string;
using std::to_string;
using std::vector;

namespace sbsearch::ephemeris
{
    bool Ephemeris::Point::operator==(const Ephemeris::Point &other) const
    {
        return (std::tie(mjd, tmtp, ra, dec, mu, mu_theta,
                         unc_a, unc_b, unc_theta,
                         rh, delta, phase, selong, true_anomaly,
                         sangle, vangle, vmag) ==
                std::tie(other.mjd, other.tmtp, other.ra, other.dec, other.mu, other.mu_theta,
                         other.unc_a, other.unc_b, other.unc_theta,
                         other.rh, other.delta, other.phase, other.selong, other.true_anomaly,
                         other.sangle, other.vangle, other.vmag));
    }

    bool Ephemeris::Point::operator!=(const Ephemeris::Point &other) const
    {
        return !(*this == other);
    }

    Ephemeris::Ephemeris(const MovingTarget &target, const Data &data, const Format f)
    {
        num_vertices_ = data.size();
        num_segments_ = (num_vertices_ == 0) ? 0 : (num_vertices_ - 1);

        target_ = target;
        data_ = data;
        format = f;

        isValid();
    }

    bool Ephemeris::isValid() const
    {
        if (!util::is_monotonically_increasing(mjd()))
            throw EphemerisError("mjd must be monotonically increasing.");

        return true;
    }

    Ephemeris Ephemeris::operator[](const int k) const
    {
        return {target_, {data(k)}, format};
    }

    Ephemeris Ephemeris::slice(const int start) const
    {
        const int i = normalize_index(start, num_vertices_);
        Data subset(data_.begin() + i, data_.end());
        return {target_, subset, format};
    }

    Ephemeris Ephemeris::slice(const int start, const int stop) const
    {
        const int i = normalize_index(start, num_vertices_);
        const int j = normalize_index(stop, num_vertices_ + 1);

        if (i > j)
            throw EphemerisError("start cannot be greater than stop.");

        return {target_, {data_.begin() + i, data_.begin() + j}, format};
    }

    std::ostream &operator<<(std::ostream &os, const Ephemeris &ephemeris)
    {
        Table table;
        if (ephemeris.format.date == Date::Format::Calendar)
            table.add(Column("date", "%s", ephemeris.date()));
        else
            table.add(Column("date", "%.6lf", ephemeris.mjd()));
        table.add(Column("tmtp", "%.6lf", ephemeris.tmtp()));
        table.add(Column("ra", "%.6lf", ephemeris.ra()));
        table.add(Column("dec", "%.6lf", ephemeris.dec()));
        table.add(Column("mu", "%.2f", ephemeris.mu()));
        table.add(Column("mu_theta", "%.3f", ephemeris.mu_theta()));
        table.add(Column("rh", "%.4f", ephemeris.rh()));
        table.add(Column("delta", "%.4f", ephemeris.delta()));
        table.add(Column("phase", "%.3f", ephemeris.phase()));
        table.add(Column("selong", "%.3f", ephemeris.selong()));
        table.add(Column("true_anomaly", "%.3f", ephemeris.true_anomaly()));
        table.add(Column("sangle", "%.3f", ephemeris.sangle()));
        table.add(Column("vangle", "%.3f", ephemeris.vangle()));
        table.add(Column("unc_a", "%.3f", ephemeris.unc_a()));
        table.add(Column("unc_b", "%.3f", ephemeris.unc_b()));
        table.add(Column("unc_th", "%.3f", ephemeris.unc_theta()));
        table.add(Column("vmag", "%.3f", ephemeris.vmag()));

        os << table;
        return os;
    }

    bool Ephemeris::operator==(const Ephemeris &other) const
    {
        return ((target_ == other.target()) && (data_ == other.data()));
    }

    const Ephemeris::Point &Ephemeris::data(const int k) const
    {
        const int i = normalize_index(k, num_vertices_);
        return data_[i];
    }

    vector<double> Ephemeris::mjd() const
    {
        return get_data_vector<vector<double>>(&Point::mjd);
    }

    vector<string> Ephemeris::date() const
    {
        vector<string> result(num_vertices_);
        std::transform(data_.begin(), data_.end(), result.begin(),
                       [](const Point &d)
                       { return Date::MJDToCalendar(d.mjd); });
        return result;
    }

    vector<optional<double>> Ephemeris::tmtp() const
    {
        return get_data_vector<vector<optional<double>>>(&Point::tmtp);
    }

    vector<double> Ephemeris::ra() const
    {
        vector<double> ra = get_data_vector<vector<double>>(&Point::ra);
        std::transform(ra.begin(), ra.end(), ra.begin(), [](const double &a)
                       { return util::normalize_angle(a, u::deg); });
        return ra;
    }

    vector<double> Ephemeris::dec() const
    {
        return get_data_vector<vector<double>>(&Point::dec);
    }

    vector<double> Ephemeris::mu() const
    {
        return get_data_vector<vector<double>>(&Point::mu);
    }

    vector<double> Ephemeris::mu_theta() const
    {
        return get_data_vector<vector<double>>(&Point::mu_theta);
    }

    vector<optional<double>> Ephemeris::unc_a() const
    {
        return get_data_vector<vector<optional<double>>>(&Point::unc_a);
    }

    vector<optional<double>> Ephemeris::unc_b() const
    {
        return get_data_vector<vector<optional<double>>>(&Point::unc_b);
    }

    vector<optional<double>> Ephemeris::unc_theta() const
    {
        return get_data_vector<vector<optional<double>>>(&Point::unc_theta);
    }

    vector<double> Ephemeris::rh() const
    {
        return get_data_vector<vector<double>>(&Point::rh);
    }

    vector<double> Ephemeris::delta() const
    {
        return get_data_vector<vector<double>>(&Point::delta);
    }

    vector<double> Ephemeris::phase() const
    {
        return get_data_vector<vector<double>>(&Point::phase);
    }

    vector<optional<double>> Ephemeris::selong() const
    {
        return get_data_vector<vector<optional<double>>>(&Point::selong);
    }

    vector<optional<double>> Ephemeris::true_anomaly() const
    {
        return get_data_vector<vector<optional<double>>>(&Point::true_anomaly);
    }

    vector<optional<double>> Ephemeris::sangle() const
    {
        return get_data_vector<vector<optional<double>>>(&Point::sangle);
    }

    vector<optional<double>> Ephemeris::vangle() const
    {
        return get_data_vector<vector<optional<double>>>(&Point::vangle);
    }

    vector<optional<double>> Ephemeris::vmag() const
    {
        return get_data_vector<vector<optional<double>>>(&Point::vmag);
    }

    int Ephemeris::num_vertices() const
    {
        return num_vertices_;
    }

    S2Point Ephemeris::vertex(const int k) const
    {
        return make_point(data(k));
    }

    vector<S2Point> Ephemeris::vertices() const
    {
        vector<S2Point> result(num_vertices_);
        for (int i = 0; i < num_vertices_; i++)
            result[i] = vertex(i);
        return result;
    }

    int Ephemeris::num_segments() const
    {
        return num_segments_;
    }

    Ephemeris Ephemeris::segment(const int k) const
    {
        const int i = normalize_index(k, num_segments_);
        return {target_, {data_[i], data_[i + 1]}, format};
    }

    vector<Ephemeris> Ephemeris::segments() const
    {
        vector<Ephemeris> eph(num_segments_);
        for (int i = 0; i < num_segments_; i++)
            eph[i] = segment(i);
        return eph;
    }

    void Ephemeris::append(const Point &new_point)
    {
        check_relative_time(*this, {new_point});
        data_.push_back(new_point);
        num_vertices_ = data_.size();
        num_segments_ = (num_vertices_ == 0) ? 0 : (num_vertices_ - 1);
    }

    void Ephemeris::append(Point &&new_point)
    {
        check_relative_time(*this, {new_point});
        data_.push_back(std::move(new_point));
        num_vertices_ = data_.size();
        num_segments_ = (num_vertices_ == 0) ? 0 : (num_vertices_ - 1);
    }

    void Ephemeris::append(const Data &new_data)
    {
        check_relative_time(*this, new_data);
        std::copy(new_data.begin(), new_data.end(), std::back_inserter(data_));
        num_vertices_ = data_.size();
        num_segments_ = (num_vertices_ == 0) ? 0 : (num_vertices_ - 1);
    }

    void Ephemeris::append(Data &&new_data)
    {
        check_relative_time(*this, new_data);
        std::move(new_data.begin(), new_data.end(), std::back_inserter(data_));
        num_vertices_ = data_.size();
        num_segments_ = (num_vertices_ == 0) ? 0 : (num_vertices_ - 1);
    }

    void Ephemeris::append(const Ephemeris &eph)
    {
        check_target_id(*this, eph);
        append(eph.data());
    }

    void Ephemeris::append(Ephemeris &&eph)
    {
        check_target_id(*this, eph);
        append(std::move(eph.data()));
    }

    int Ephemeris::normalize_index(const int k, const int max)
    {
        if ((k < -max) || (k >= max))
            throw EphemerisError("invalid index " + std::to_string(k) +
                                 " given number of elements: " + std::to_string(max));
        return k + ((k >= 0) ? 0 : max);
    }

    void Ephemeris::check_target_id(const Ephemeris &a, const Ephemeris &b)
    {
        if (a.target().moving_target_id() != b.target().moving_target_id())
            throw EphemerisError("attempted to append an ephemeris with a different object ID: " +
                                 a.target().to_string() + " and " + b.target().to_string());
    }

    void Ephemeris::check_relative_time(const Ephemeris &a, const Ephemeris::Data &b)
    {
        // check that b's time axis follows a
        if (a.num_vertices() > 0 && (a.data().back().mjd > b[0].mjd))
            throw EphemerisError("attempting to append ephemeris data with an earlier mjd: compare" +
                                 to_string(a.data().back().mjd) + " to " +
                                 to_string(b[0].mjd));

        // check that b's time axis is in order
        if (b.size() > 1)
        {
            auto i = std::adjacent_find(b.begin(), b.end(),
                                        [](const auto &left, const auto &right)
                                        { return left.mjd > right.mjd; });
            if (i != b.end())
                throw EphemerisError("mjd must be monotonically increasing");
        }
    }
}

namespace boost::json
{
    void tag_invoke(const value_from_tag &, value &jv, const Ephemeris::Point &point)
    {
        jv = {
            {"date", point.mjd},
            {"tmtp", value_from(point.tmtp)},
            {"ra", point.ra},
            {"dec", point.dec},
            {"mu", point.mu},
            {"mu_theta", point.mu_theta},
            {"unc_a", value_from(point.unc_a)},
            {"unc_b", value_from(point.unc_b)},
            {"unc_theta", value_from(point.unc_theta)},
            {"rh", point.rh},
            {"delta", point.delta},
            {"phase", point.phase},
            {"selong", value_from(point.selong)},
            {"true_anomaly", value_from(point.true_anomaly)},
            {"sangle", value_from(point.sangle)},
            {"vangle", value_from(point.vangle)},
            {"vmag", value_from(point.vmag)},
        };
    }

    Ephemeris::Point tag_invoke(const value_to_tag<Ephemeris::Point> &, const value &jv)
    {
        if (!jv.if_object())
            throw sbsearch::ParseError("expected an object, got " +
                                       std::string(sbsearch::json::to_string(jv.kind())));

        double mjd;
        if (auto p = jv.at("date").if_string())
            mjd = sbsearch::Date(*p).mjd();
        else
            mjd = jv.at("date").get_double();

        return {
            mjd,
            value_to<optional<double>>(jv.at("tmtp")),
            jv.at("ra").get_double(),
            jv.at("dec").get_double(),
            jv.at("mu").get_double(),
            jv.at("mu_theta").get_double(),
            value_to<optional<double>>(jv.at("unc_a")),
            value_to<optional<double>>(jv.at("unc_b")),
            value_to<optional<double>>(jv.at("unc_theta")),
            jv.at("rh").get_double(),
            jv.at("delta").get_double(),
            jv.at("phase").get_double(),
            value_to<optional<double>>(jv.at("selong")),
            value_to<optional<double>>(jv.at("true_anomaly")),
            value_to<optional<double>>(jv.at("sangle")),
            value_to<optional<double>>(jv.at("vangle")),
            value_to<optional<double>>(jv.at("vmag")),
        };
    }

    void tag_invoke(const value_from_tag &, value &jv, const Ephemeris::Data &data)
    {
        jv.emplace_array();
        for (auto const &point : data)
            jv.as_array().emplace_back(value_from(point));
    }

    Ephemeris::Data tag_invoke(const value_to_tag<Ephemeris::Data> &, const value &jv)
    {
        if (!jv.if_array())
            throw sbsearch::ParseError("expected an array, got " +
                                       std::string(sbsearch::json::to_string(jv.kind())));

        Ephemeris::Data data;
        int n = jv.as_array().size();
        data.reserve(n);
        for (int i = 0; i < n; i++)
            data.push_back(value_to<Ephemeris::Point>(jv.at(i)));
        return data;
    }

    void tag_invoke(const value_from_tag &, value &jv, const Ephemeris &eph)
    {
        jv.emplace_object();
        jv.as_object().emplace("target", value_from(eph.target()));
        jv.as_object().emplace("data", array{});

        for (auto const &point : eph.data())
        {
            object obj = value_from(point).as_object();
            jv.at("data").as_array().emplace_back(object{});
            for (auto const &[key, value] : obj)
            {
                if ((eph.format.date == sbsearch::Date::Format::Calendar) && (key == "date"))
                    jv.at("data").as_array().back().as_object().emplace(
                        "date", sbsearch::Date::MJDToCalendar(value.as_double()));
                else
                    jv.at("data").as_array().back().as_object().emplace(key, value);
            }
        }
    }

    Ephemeris tag_invoke(const value_to_tag<Ephemeris> &, const value &jv)
    {
        if (!jv.if_object())
            throw sbsearch::ParseError("expected an object, got " +
                                       std::string(sbsearch::json::to_string(jv.kind())));

        return Ephemeris(value_to<sbsearch::MovingTarget>(jv.at("target")),
                         value_to<Ephemeris::Data>(jv.at("data")));
    }
}