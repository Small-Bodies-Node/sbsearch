#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <regex>
#include <string>
#include <optional>

#include "sbsearch/env.h"
#include "sbsearch/logging.h"

using std::endl;
using std::optional;
using std::string;
namespace fs = std::filesystem;

namespace sbsearch
{
    Environment::Environment()
    {
        // First, get values from environment
        if (const char *var = std::getenv("SBS_DATABASE"))
            database.emplace(var);

        if (const char *var = std::getenv("SBS_LOG_FILE"))
            log_file.emplace(var);

        // environment takes precedence
        if (database && log_file)
            return;

        // Then, check in .env file.  Find the first .env in the current
        // directory, or any parent.
        fs::path path = fs::current_path();
        while (path.has_parent_path())
        {
            if (fs::exists(path / ".env") || (path == path.parent_path()))
                break;
            path = path.parent_path();
        }
        path /= ".env";

        if (!fs::exists(path))
            return;

        Logger::info() << "Found " << path << std::endl;

        std::ifstream input(path, input.binary | input.in);
        if (input.is_open())
        {
            std::regex pattern("\\s*(\\w+)\\s*=\\s*(.+?)\\s*(?=$)");
            std::smatch matches;
            for (string line; std::getline(input, line);)
            {
                std::regex_search(line, matches, pattern);
                if (!matches.empty())
                {
                    if (!database && (matches[1] == "SBS_DATABASE"))
                        database.emplace(matches[2]);
                    else if (!log_file && (matches[1] == "SBS_LOG_FILE"))
                        log_file.emplace(matches[2]);
                }
            }
        }
    }
}