//   MoleKing //
//
//   File:        [Frame.hpp]
//
//   Description: ['Rotate vectors (e.g. an electric field) between two Cartesian frames.']

#ifndef Frame_hpp
#define Frame_hpp

#include <vector>

using namespace std;

// R is the 3x3 rotation returned by Molecule::alignFrame (new = R * old).
// rotateVector:        old frame -> aligned frame, returns R * v.
// inverseRotateVector: aligned frame -> old frame, returns R^T * v.
vector<double> rotateVector(const vector<vector<double>>& R, const vector<double>& v);
vector<double> inverseRotateVector(const vector<vector<double>>& R, const vector<double>& v);

#endif /* Frame_hpp */
