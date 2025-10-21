#ifndef INTERPOLATION_H
#define INTERPOLATION_H

#include <vector>
#include <cstddef>

size_t findClosestIndexBelow(const std::vector<double>& vec, double target) {
    size_t idx = 0;
    double min_dist = 1000;
    double dist;
    for (size_t i = 0; i < vec.size(); ++i) {
        if (vec[i] > target) {
            break;
        }
        dist = abs(vec[i] - target);
        if (dist < min_dist) {
            idx = i;
            min_dist = dist;
        }
    }
    return idx;
}

double interp2(
    std::vector<std::vector<double>> data_mat, 
    std::vector<double> row_headers, 
    std::vector<double> col_headers, 
    const double x, 
    const double y) {
        double x1 = findClosestIndexBelow(row_headers, x);
        double x2 = x1 + 1;
        double y1 = findClosestIndexBelow(col_headers, y);
        double y2 = y1 + 1;
        double val_x1y1 = data_mat[x1][y1];
        double val_x1y2 = data_mat[x1][y2];
        double val_x2y1 = data_mat[x2][y1];
        double val_x2y2 = data_mat[x2][y2];
        double R1 = val_x1y1 + (x - row_headers[x1])/(row_headers[x2] - row_headers[x1]) * (val_x2y1 - val_x1y1);
        double R2 = val_x1y2 + (x - row_headers[x1])/(row_headers[x2] - row_headers[x1]) * (val_x2y2 - val_x1y2);
        double val = R2 + (y - col_headers[y2])/(col_headers[y2] - col_headers[y1] ) * (R1 - R2);
        return val;
}

double interp3(
    const std::vector<std::vector<std::vector<double>>> data_mats, 
    const std::vector<double> row_headers, 
    const std::vector<double> col_headers,
    const std::vector<double> separators,
    const double x,
    const double y,
    const double z) {
        double z1 = findClosestIndexBelow(separators, z);
        double z2 = z1 + 1;
        double R1 = interp2(data_mats[z1], row_headers, col_headers, x, y);
        double R2 = interp2(data_mats[z2], row_headers, col_headers, x, y);
        double val = R2 + (z - z1)/(z2 - z1) * (R1 - R2);
        return val;
}
#endif