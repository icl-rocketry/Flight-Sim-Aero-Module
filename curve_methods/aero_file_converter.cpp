#include <iostream>
#include <vector>
#include <string>
#include <sstream>
#include <fstream>
#include <stdexcept>
#include <map>

struct DataTable {
    std::vector<double> row_headers;   
    std::vector<double> col_headers;   
    std::vector<std::vector<double>> data; 
};

using TableRow = std::vector<double>;
using Table = std::vector<std::vector<double>>;
using TableStack = std::map<double, DataTable>;

std::vector<std::string> split(const std::string& s, char delimeter, std::vector<double>& vars) {
    std::vector<std::string> tokens;
    std::string token;
    std::istringstream tokenstream(s);
    while (std::getline(tokenstream, token, delimeter)) {
        tokens.push_back(token);
    }
    return tokens;
}

Table parse_2d(std::string filename) {
    std::ifstream data_file(filename);
    if (!data_file.is_open()) {
        std::cerr << "Error: cannot open file" << std::endl;
    }
    Table data_table; 
    std::string data_line;
    double value;
    while (std::getline(data_file, data_line)) {
        data_line = trim(data_line);
        std::stringstream ss;
        TableRow row;
        ss << data_line;
        while (ss >> value) {
            row.push_back(value);
        }
        data_table.push_back(row);
    }
    return data_table;
    
}

TableStack parse_3d(std::string filename, char delimeter) {
    std::ifstream data_file(filename);
    if (!data_file.is_open()) {
        std::cerr << "Error: cannot open file" << std::endl;
    }
    std::string line;
    std::getline(data_file, line);
    while (std::getline(data_file, line)) {
        std::istringstream(line) ss;
        
    }
    std::string table;
    std::string line;
    double table_var;
    while (std::getline(data_file, table, delimeter)) {
        std::istringstream ss(table);
        while (std::getline(ss, line)) {
            line = trim(line);

        }
    }
    return multi_table;
}

std::string trim(const std::string& str) {
    size_t first = str.find_first_not_of(" \t\n\r");
    if (std::string::npos == first) return str;
    size_t last = str.find_last_not_of(" \t\n\r");
    return str.substr(first, (last - first + 1));
}

std::vector<std::string> split(const std::string& s, char delimiter) {
    std::vector<std::string> tokens;
    std::string token;
    std::istringstream tokenStream(s);
    while (std::getline(tokenStream, token, delimiter)) {
        tokens.push_back(token);
    }
    return tokens;
}

SimpleTable parseSimpleCSV(std::istream& input) {
    SimpleTable table;
    std::string line;
    while (std::getline(input, line)) {
        line = trim(line);
        if (line.empty()) continue;

        std::vector<std::string> tokens = split(line, ',');
        std::vector<double> row;
        for (const auto& token : tokens) {
            if (!token.empty()) {
                row.push_back(std::stod(token));
            }
        }
        table.push_back(row);
    }
    return table;
}

InterpolationTable parseInterpolationTableCSV(std::istream& input) {
     table;
    std::string line;

    // 1. Skip the first header line (e.g., "M,F,,,,,,")
    std::getline(input, line);

    // 2. Read the column headers from the second line
    std::getline(input, line);
    std::vector<std::string> col_header_tokens = split(trim(line), ',');
    for (size_t i = 1; i < col_header_tokens.size(); ++i) { // Skip the first element (e.g., "alpha")
        if(!col_header_tokens[i].empty())
            table.col_headers.push_back(std::stod(col_header_tokens[i]));
    }

    // 3. Read the data rows
    while (std::getline(input, line)) {
        line = trim(line);
        if (line.empty()) continue;

        std::vector<std::string> tokens = split(line, ',');
        if (tokens.size() < 2) continue;

        // First element is the row header
        table.row_headers.push_back(std::stod(tokens[0]));

        // The rest are data
        std::vector<double> data_row;
        for (size_t i = 1; i < tokens.size(); ++i) {
             if(!tokens[i].empty())
                data_row.push_back(std::stod(tokens[i]));
        }
        table.data.push_back(data_row);
    }
    return table;
}

MultiTable parseMultiTableCSV(std::istream& input) {
    MultiTable multi_table;
    std::string line;
    double current_mach = -1.0;

    while (std::getline(input, line)) {
        line = trim(line);
        if (line.empty()) continue;

        std::vector<std::string> tokens = split(line, ',');
        
        // Detect a new table by checking for the "M,..." pattern
        if (tokens.size() > 1 && trim(tokens[0]) == "M" && !tokens[1].empty()) {
            current_mach = std::stod(tokens[1]);
            
            // Skip the next line which is the secondary header (e.g., "dbd2,Cdb...")
            std::getline(input, line); 

            // Read column headers
            std::getline(input, line);
            InterpolationTable table;
            std::vector<std::string> col_header_tokens = split(trim(line), ',');
            for (size_t i = 1; i < col_header_tokens.size(); ++i) {
                if(!col_header_tokens[i].empty())
                    table.col_headers.push_back(std::stod(col_header_tokens[i]));
            }
            
            // Read data for this table
            while(input.peek() != '\n' && input.peek() != 'M' && std::getline(input, line)) {
                line = trim(line);
                if (line.empty() || line.rfind("M,", 0) == 0) {
                    // If we found the start of the next block, we need to put the line back
                    // This is a bit tricky, but for this specific format we can just break
                    break;
                }

                std::vector<std::string> data_tokens = split(line, ',');
                if(data_tokens.size() < 2) continue;

                table.row_headers.push_back(std::stod(data_tokens[0]));
                std::vector<double> data_row;
                for (size_t i = 1; i < data_tokens.size(); ++i) {
                     if(!data_tokens[i].empty())
                        data_row.push_back(std::stod(data_tokens[i]));
                }
                table.data.push_back(data_row);
            }
            multi_table[current_mach] = table;
        }
    }
    return multi_table;
}


int main() {
    // --- 1. Example for a simple CSV (like dragCurve.csv) ---
    std::cout << "--- Parsing simple CSV (dragCurve.csv) ---\n";
    std::istringstream simple_csv_data("0.03,0.521\n0.03,0.522\n0.03,0.523\n");
    SimpleTable simple_table = parseSimpleCSV(simple_csv_data);
    std::cout << "Parsed " << simple_table.size() << " rows.\n";
    std::cout << "First row: " << simple_table[0][0] << ", " << simple_table[0][1] << "\n\n";

    // --- 2. Example for a 2D table with headers (like angleDrag.csv) ---
    std::cout << "--- Parsing 2D interpolation table (angleDrag.csv) ---\n";
    std::istringstream table_csv_data(
        "M,F,,,,,\n"
        "alpha,0,1,2,4,6\n"
        "0,1,1,1.13,1.27,1.43\n"
        "1,1,1,1.13,1.27,1.43\n"
    );
    InterpolationTable interp_table = parseInterpolationTableCSV(table_csv_data);
    std::cout << "Parsed " << interp_table.col_headers.size() << " columns and " << interp_table.row_headers.size() << " data rows.\n";
    std::cout << "First column header: " << interp_table.col_headers[0] << "\n";
    std::cout << "First row header: " << interp_table.row_headers[0] << "\n";
    std::cout << "Data at (0,0): " << interp_table.data[0][0] << "\n\n";

    // --- 3. Example for a multi-table file (like baseDragSupersonic.csv) ---
    std::cout << "--- Parsing multi-table file (baseDragSupersonic.csv) ---\n";
    std::istringstream multi_table_csv_data(
        "M,1.5,,,,,\n"
        "dbd2,Cdb,,,,,\n"
        "beta,1,2,3,4\n"
        "0,0,0,0,0\n"
        "0.1,0.023,0.014,0.01,0.007\n"
        "\n"
        "M,2.0,,,,,\n"
        "dbd2,Cdb,,,,,\n"
        "beta,1,2,3,4\n"
        "0,0,0,0,0\n"
        "0.1,0.03,0.02,0.015,0.01\n"
    );
    MultiTable multi_table = parseMultiTableCSV(multi_table_csv_data);
    std::cout << "Parsed " << multi_table.size() << " tables from the file.\n";
    for(auto const& [mach, table] : multi_table) {
        std::cout << "  - Table for Mach = " << mach << " has " << table.data.size() << " data rows.\n";
    }
    std::cout << "Data for M=2.0 at (beta=0.1, col=2): " << multi_table[2.0].data[1][1] << "\n";


    return 0;
}