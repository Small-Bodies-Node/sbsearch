#ifndef SBS_EXCEPTIONS_H_
#define SBS_EXCEPTIONS_H_

#include <stdexcept>
#include <iostream>
#include "sbsearch/logging.h"

namespace sbsearch
{
    class SBSException : public std::runtime_error
    {
    public:
        SBSException(const std::string &what_arg) : std::runtime_error(what_arg)
        {
            Logger::error() << what_arg << std::endl;
        }
    };

    class CliError : public SBSException
    {
    public:
        CliError(const std::string &what_arg) : SBSException("Command-line interface error (" + what_arg + ")") {}
    };

    class CsvError : public SBSException
    {
    public:
        CsvError(const std::string &what_arg) : SBSException("CSV error (" + what_arg + ")") {}
    };

    class DatabaseError : public SBSException
    {
    public:
        DatabaseError(const std::string &what_arg) : SBSException("Database error (" + what_arg + ")") {}
    };

    class DateError : public SBSException
    {
    public:
        DateError(const std::string &what_arg) : SBSException("Date error (" + what_arg + ")") {}
    };

    class EphemerisError : public SBSException
    {
    public:
        EphemerisError(const std::string &what_arg) : SBSException("Ephemeris error (" + what_arg + ")") {}
    };

    class FileError : public SBSException
    {
    public:
        FileError(const std::string &what_arg) : SBSException("File error (" + what_arg + ")") {}
    };

    class HorizonsError : public SBSException
    {
    public:
        HorizonsError(const std::string &what_arg) : SBSException("Horizons error (" + what_arg + ")") {}
    };

    class KeyError : public SBSException
    {
    public:
        KeyError(const std::string &what_arg) : SBSException("Key error (" + what_arg + ")") {}
    };

    class MovingTargetError : public SBSException
    {
    public:
        MovingTargetError(const std::string &what_arg) : SBSException("Moving target error (" + what_arg + ")") {}
    };

    class ObservatoryError : public SBSException
    {
    public:
        ObservatoryError(const std::string &what_arg) : SBSException("Observatory error (" + what_arg + ")") {}
    };

    class ObservationError : public SBSException
    {
    public:
        ObservationError(const std::string &what_arg) : SBSException("Observation error (" + what_arg + ")") {}
    };

    class OrbitError : public SBSException
    {
    public:
        OrbitError(const std::string &what_arg) : SBSException("Orbit error (" + what_arg + ")") {}
    };

    class ParseError : public SBSException
    {
    public:
        ParseError(const std::string &what_arg) : SBSException("Parse error (" + what_arg + ")") {}
    };

    class QueueError : public SBSException
    {
    public:
        QueueError(const std::string &what_arg) : SBSException("Queue error (" + what_arg + ")") {}
    };

    class SearchError : public SBSException
    {
    public:
        SearchError(const std::string &what_arg) : SBSException("Search error (" + what_arg + ")") {}
    };

    class TableError : public SBSException
    {
    public:
        TableError(const std::string &what_arg) : SBSException("Table error (" + what_arg + ")") {}
    };

    class ValueError : public SBSException
    {
    public:
        ValueError(const std::string &what_arg) : SBSException("Value error (" + what_arg + ")") {}
    };
}

#endif // SBS_EXCEPTIONS_H_