//   MoleKing //
//
//   File:        [Frame.cpp]
//
//   Description: ['Rotate vectors (e.g. an electric field) between two Cartesian frames.']

#include "Frame.hpp"
#include <stdexcept>

// Both functions need a 3x3 matrix and a 3-component vector.
static void checkSizes(const vector<vector<double>>& R, const vector<double>& v)
{
    if (R.size() != 3 || R[0].size() != 3 || R[1].size() != 3 || R[2].size() != 3)
    {
        throw invalid_argument("The rotation matrix must be 3x3.");
    }
    if (v.size() != 3)
    {
        throw invalid_argument("The vector must have 3 components.");
    }
}

vector<double> rotateVector(const vector<vector<double>>& R, const vector<double>& v)
{
    checkSizes(R, v);
    vector<double> result(3, 0.0);
    for (int i = 0; i < 3; i++)
    {
        for (int j = 0; j < 3; j++)
        {
            result[i] += R[i][j] * v[j];   // (R v)_i
        }
    }
    return result;
}

vector<double> inverseRotateVector(const vector<vector<double>>& R, const vector<double>& v)
{
    checkSizes(R, v);
    vector<double> result(3, 0.0);
    for (int i = 0; i < 3; i++)
    {
        for (int j = 0; j < 3; j++)
        {
            result[i] += R[j][i] * v[j];   // (R^T v)_i; R^T is the inverse of a rotation
        }
    }
    return result;
}
