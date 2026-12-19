#include <charconv>
#include <string>
#include <string_view>
#include <vector>
#include <s2/s2latlng.h>
#include <s2/s2loop.h>
#include <s2/s2point.h>
#include <s2/s2polygon.h>

#include "sbsearch/config.h"
#include "sbsearch/exceptions.h"
#include "sbsearch/util/string.h"

using std::string;
using std::string_view;
using std::vector;

namespace sbsearch::util
{
    string pluralize(int count, string_view singular, string_view plural)
    {
        return string(count == 1 ? singular : plural);
    }

    vector<string> split(std::string_view str, const char delimiter)
    {
        int start = 0, end;
        vector<string> parts;
        while ((end = str.find(delimiter, start)) != string::npos)
        {
            parts.emplace_back(str.substr(start, end - start));
            start = end + 1;
        }

        if (start < str.length())
            parts.emplace_back(str.substr(start)); // remainder of string

        return parts;
    }

    string_view strip(std::string_view str)
    {
        string::size_type start = str.find_first_not_of(" ");
        string::size_type stop = str.find_last_not_of(" ");
        if (stop == string::npos)
            return "";
        return str.substr(start, stop - start + 1);
    }

    double string_view_to_double(string_view s)
    {
        double d;
        auto [ptr, ec] = std::from_chars(s.data(), s.data() + s.size(), d);
        if (ec != std::errc())
        {
            std::error_code error_code = std::make_error_code(ec);
            throw ValueError("cannot parse string as double: " +
                             error_code.message());
        }
        return d;
    }

    optional<double> string_view_to_optional_double(string_view s)
    {
        if (s.size() == 0)
            return {};

        double d;
        auto [ptr, ec] = std::from_chars(s.data(), s.data() + s.size(), d);
        if (ec != std::errc())
        {
            std::error_code error_code = std::make_error_code(ec);
            throw ValueError("cannot parse string as double: " +
                             error_code.message());
        }
        return d;
    }

    string dtos(double value, int precision)
    {
        const size_t buf_size = 64;
        char buf[buf_size]{};
        auto [ptr, ec] = std::to_chars(buf, buf + buf_size, value, std::chars_format::fixed, precision);
        if (ec != std::errc())
        {
            std::error_code error_code = std::make_error_code(ec);
            throw ValueError("cannot convert double to string: " +
                             error_code.message());
        }
        return string(buf, ptr - buf);
    }
}