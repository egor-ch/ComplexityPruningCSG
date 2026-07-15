#pragma once

#include <algorithm>
#include <array>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>
#if defined(_WIN32)
#include <io.h>
#else
#include <unistd.h>
#endif

#include "stream_state_saver.hpp"

namespace geometry_kernel::test_utils {

// Open an ofstream, creating any missing parent directories first.
inline std::ofstream open_ofstream(const std::string& file_path) {
    const std::filesystem::path path(file_path);
    if (path.has_parent_path()) {
        std::filesystem::create_directories(path.parent_path());
    }
    return std::ofstream(path);
}

struct ConsolePalette {
    const char* reset;
    const char* title;
    const char* label;
    const char* value;
    const char* metrics;
};

inline ConsolePalette make_console_palette() {
#if defined(_WIN32)
    const bool enabled = _isatty(_fileno(stdout)) != 0;
#else
    const bool enabled = ::isatty(fileno(stdout)) != 0;
#endif
    if (!enabled) return {"", "", "", "", ""};
    return {"\033[0m", "\033[1;36m", "\033[1;33m", "\033[1;32m", ""};
}

struct TableColumn {
    const char* header;
    int width;
    bool numeric;
};

inline constexpr std::array<TableColumn, 14> kTableColumns{
    TableColumn{"threshold", 10, true},
    TableColumn{"true_level_max", 15, true},
    TableColumn{"true_level_w_avg", 17, true},
    TableColumn{"rpn_length_max", 15, true},
    TableColumn{"rpn_length_w_avg", 17, true},
    TableColumn{"true_octree_size_mb", 20, true},
    TableColumn{"nodes_num", 10, true},
    TableColumn{"leaves_num", 11, true},
    TableColumn{"voxel_tree_constr (us)", 23, true},
    TableColumn{"pruning (us)", 13, true},
    TableColumn{"pruning_per_node (ns)", 22, true},
    TableColumn{"avg_ns_trav_per_point", 22, true},
    TableColumn{"avg_ns_expr_per_point", 22, true},
    TableColumn{"avg_ns_per_point", 17, true}};

inline std::string format_double(double value) {
    std::ostringstream oss;
    oss << std::setprecision(6) << value;
    return oss.str();
}

template<size_t N>
inline void print_table_separator(
    const ConsolePalette& colors, const std::array<TableColumn, N>& columns) {
    StreamStateSaver guard(std::cout);
    if (colors.title[0] != '\0') std::cout << colors.title;
    std::cout << '+';
    for (const auto& column : columns) {
        std::cout << std::string(static_cast<size_t>(column.width + 1), '-');
        std::cout << '+';
    }
    if (colors.title[0] != '\0') std::cout << colors.reset;
    std::cout << '\n';
}

inline void print_table_separator(const ConsolePalette& colors) {
    print_table_separator(colors, kTableColumns);
}

template<size_t N>
inline void print_table_header(
    const ConsolePalette& colors, const std::array<TableColumn, N>& columns) {
    print_table_separator(colors, columns);
    StreamStateSaver guard(std::cout);
    if (colors.title[0] != '\0') std::cout << colors.title;
    std::cout << '|';
    for (const auto& column : columns) {
        std::cout << ' ' << std::left << std::setw(column.width) << column.header << '|';
    }
    if (colors.title[0] != '\0') std::cout << colors.reset;
    std::cout << '\n';
    print_table_separator(colors, columns);
}

inline void print_table_header(const ConsolePalette& colors) {
    print_table_header(colors, kTableColumns);
}

template<size_t N>
inline void print_table_row(
    const ConsolePalette& colors, const std::array<TableColumn, N>& columns,
    const std::array<std::string, N>& cells) {
    StreamStateSaver guard(std::cout);
    if (colors.metrics[0] != '\0') std::cout << colors.metrics;
    std::cout << '|';
    for (size_t i = 0; i < columns.size(); ++i) {
        const auto& column = columns[i];
        std::cout << ' ';
        if (column.numeric) {
            std::cout << std::right;
        } else {
            std::cout << std::left;
        }
        std::cout << std::setw(column.width) << cells[i] << '|';
    }
    if (colors.metrics[0] != '\0') std::cout << colors.reset;
    std::cout << '\n';
}

inline void print_table_row(
    const ConsolePalette& colors, const std::array<std::string, kTableColumns.size()>& cells) {
    print_table_row(colors, kTableColumns, cells);
}

template<size_t N>
inline void print_table_footer(
    const ConsolePalette& colors, const std::array<TableColumn, N>& columns) {
    print_table_separator(colors, columns);
    std::cout << '\n';
}

inline void print_table_footer(const ConsolePalette& colors) {
    print_table_footer(colors, kTableColumns);
}

inline std::string escape_csv_field(std::string_view value) {
    const bool needs_quotes = value.find(',') != std::string_view::npos ||
                              value.find('"') != std::string_view::npos ||
                              value.find('\n') != std::string_view::npos;
    if (!needs_quotes) return std::string(value);

    std::string escaped;
    escaped.reserve(value.size() + 2);
    escaped.push_back('"');
    for (char ch : value) {
        if (ch == '"') escaped.push_back('"');
        escaped.push_back(ch);
    }
    escaped.push_back('"');
    return escaped;
}

template<size_t N>
inline std::string table_rows_to_csv(
    const std::array<TableColumn, N>& columns,
    const std::vector<std::array<std::string, N>>& rows) {
    std::ostringstream oss;
    for (size_t i = 0; i < columns.size(); ++i) {
        if (i != 0) oss << ',';
        oss << escape_csv_field(columns[i].header);
    }
    oss << '\n';

    for (const auto& row : rows) {
        for (size_t i = 0; i < row.size(); ++i) {
            if (i != 0) oss << ',';
            oss << escape_csv_field(row[i]);
        }
        oss << '\n';
    }

    return oss.str();
}

inline std::string table_rows_to_csv(
    const std::vector<std::array<std::string, kTableColumns.size()>>& rows) {
    return table_rows_to_csv(kTableColumns, rows);
}

template<size_t N>
inline std::vector<std::array<std::string, N>> read_csv_rows(const std::string& file_path) {
    std::vector<std::array<std::string, N>> rows;
    std::ifstream input(file_path);
    if (!input.is_open()) {
        return rows;
    }
    std::string line;
    bool header_skipped = false;
    while (std::getline(input, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty()) {
            continue;
        }
        if (!header_skipped) {
            header_skipped = true;
            continue;
        }
        std::array<std::string, N> row{};
        std::stringstream line_stream(line);
        std::string field;
        size_t col_idx = 0;
        while (col_idx < N && std::getline(line_stream, field, ',')) {
            row.at(col_idx) = field;
            ++col_idx;
        }
        rows.push_back(row);
    }
    return rows;
}

template<size_t N>
inline void merge_csv_by_key(
    const std::string& file_path, const std::array<TableColumn, N>& columns,
    const std::vector<std::array<std::string, N>>& new_rows, size_t key_column = 0,
    bool descending = true) {
    auto parse_key = [](const std::string& text) -> double {
        try {
            return std::stod(text);
        } catch (...) {
            return 0.0;
        }
    };

    auto rows = read_csv_rows<N>(file_path);

    for (const auto& new_row : new_rows) {
        const double new_key = parse_key(new_row.at(key_column));
        auto same = std::find_if(rows.begin(), rows.end(), [&](const auto& existing) {
            return parse_key(existing.at(key_column)) == new_key;
        });
        if (same != rows.end()) {
            *same = new_row;
            continue;
        }
        auto pos = std::find_if(rows.begin(), rows.end(), [&](const auto& existing) {
            const double existing_key = parse_key(existing.at(key_column));
            return descending ? (existing_key < new_key) : (existing_key > new_key);
        });
        rows.insert(pos, new_row);
    }

    std::ofstream output = open_ofstream(file_path);
    output << table_rows_to_csv(columns, rows);
}

inline void merge_csv_by_key(
    const std::string& file_path,
    const std::vector<std::array<std::string, kTableColumns.size()>>& new_rows,
    size_t key_column = 0, bool descending = true) {
    merge_csv_by_key(file_path, kTableColumns, new_rows, key_column, descending);
}

} // namespace geometry_kernel::test_utils
