#include <initializer_list>
#include <string>
#include <string_view>
#include <vector>
#include <boost/json.hpp>

#include "sbsearch/config.h"
#include "sbsearch/exceptions.h"
#include "sbsearch/json.h"
#include "sbsearch/util/string.h"

using namespace sbsearch;
using std::string;
using std::string_view;
using std::vector;

namespace sbsearch::json
{
    string_view to_string(boost::json::kind k)
    {
        switch (k)
        {
        case boost::json::kind::null:
            return "null";
        case boost::json::kind::bool_:
            return "boolean";
        case boost::json::kind::int64:
            return "int64";
        case boost::json::kind::uint64:
            return "uint64";
        case boost::json::kind::double_:
            return "double";
        case boost::json::kind::string:
            return "string";
        case boost::json::kind::array:
            return "array";
        case boost::json::kind::object:
            return "object";
        default:
            return "unknown";
        }
    }

    long double get_string_as_long_double(boost::json::object &obj,
                                          std::initializer_list<string_view> keys)
    {
        for (string_view key : keys)
            if (obj.contains(key))
            {
                if (auto p = obj[key].if_string())
                {
                    char *end{};
                    return std::strtold(p->data(), &end);
                }
                throw ValueError(string(key) + " is not a string");
            }

        // no keys were present
        throw KeyError(util::join(vector<string_view>(keys), ", "));
    };

    optional<long double> get_string_as_optional_long_double(boost::json::object &obj,
                                                             std::initializer_list<string_view> keys)
    {
        for (string_view key : keys)
            if (obj.contains(key))
                if (obj[key].is_null())
                    return std::nullopt;
                else
                    return get_string_as_long_double(obj, {key});

        // no more keys to try
        return std::nullopt;
    };
}
