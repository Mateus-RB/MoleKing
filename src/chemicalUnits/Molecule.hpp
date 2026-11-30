//   MoleKing //
//
//   File:        [Molecule.hpp]
//
//   Author(s):   ['LEEDMOL Reserch Group']
//   Site(s):     ['https://www.researchgate.net/lab/LEEDMOL-Heibbe-Cristhians-Research-Group-Heibbe-Cristhian-B-De-Oliveira']
//   Email(s):    ['heibbe@ufg.br']
//   Credits:     ['Copyright © 2023 LEEDMOL. All rights reserved.']
//   Date:        ['17.01.2023']
//   Version:     ['1.6.0']
//   Status:      ['Development']
//   Language:    ['C++','Python']
//   Description: ['A python module written in C++ for theoretical chemistry']


#ifndef Molecule_hpp
#define Molecule_hpp

#include <stdio.h>
#include <string>
#include <fstream>
#include <iomanip>
#include <sstream>
#include "../myMath/MassCenter.hpp"
#include "AtomicScale.hpp"
#include "OPLSff.hpp"
#include "../myMath/Geometry.hpp"
#include "../myMath/Matrix.hpp"
#include <iterator>
#include <algorithm>
#include <vector>
#include <memory>
#include "../../include/Eigen/Eigen"
#include <cmath>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

class Molecule{

private:
    Vector3D unitVector(Vector3D vector);
    // Each atom lives in its own memory and is shared (reference-counted) between the molecule
    // and any Python Atom object obtained from it, so such objects never point to freed memory.
    typedef vector< shared_ptr<Atom> > AtomList;
    double VDWRatio;
    AtomList molecule;
    typedef vector<ChargePoint> ChargeList;
    ChargeList chargePoint;
    typedef vector < vector <int> > VectorsInt;
    // Topology stored as atom indices only: {i, j}, {i, j, k}, {i, j, k, l}.
    // (Geometry objects were stored here before, but nothing ever read them.)
    vector < vector <int> > bonds;
    vector < vector <int> > angles;
    vector < vector <int> > dihedrals;
    int multiplicity, charge;
    double angleToSpinInAref(int ref, char axisName);   
    void getBonds();
    void getAngles();
    void getDihedrals();
    vector<double> minNmaxValue(vector <double> v);
    vector<int> getBonded(int atomIndex);
    void doIRC();
    // Forget bonds/angles/dihedrals; called whenever atoms are added, removed or reordered,
    // so getIRC*() recomputes them instead of returning a stale list.
    void clearTopology();
    // B-29: throws out_of_range (IndexError) "<where>: atom index i is outside 0 to n-1 (n atoms)."
    void checkAtomIndex(int index, const char* where) const;
    string zmatrix = "";
    void reorderMolecule(vector<int> fixedAtoms);
    // Body of toGJF; called on a copy so the caller's molecule is never modified.
    void writeGJF(string fileName, string method, string basis, string addKeywords, string midKeywords, string endKeywords, int charge, int multiplicity, bool zmatrix, vector<double> EField, vector<int> bondFixer, int modHF, int mem, int procs);


public:
    typedef AtomList::iterator iterator;
    typedef AtomList::const_iterator const_iterator;

    Molecule();
    ~Molecule();
    // Copying a molecule copies its atoms (new Atom objects), so the copy is independent.
    Molecule(const Molecule& other);
    Molecule& operator=(const Molecule& other);
    void toXYZ(string fileName = "MK_Molecule.xyz");
    void toGJF(string fileName = "MK_Molecule.gjf", string method = "B3LYP", string basis = "6-311g(d)", string addKeywords = "", string midKeywords = "", string endKeywords = "", int charge = 0, int multiplicity = 1, bool zmatrix=0, vector<double> EField = {}, vector<int> bondFixer = {}, int modHF = -1, int mem = 4, int procs = 1);
    void addChargePoints(double xPos, double yPos, double zPos, double charge);
    void addChargePoints(ChargePoint cp);
    void addAtom(string atomSymbol, double xPos, double yPos, double zPos, double atomicCharge = 0.0, bool freezeCode_ = 0);
    void addAtom(int atomNumber, double xPos, double yPos, double zPos, double atomicCharge = 0.0, bool freezeCode_ = 0);
    void addAtom(Atom atom);
    vector <string> getAtom(int number, bool symbol = 0);
    Atom& getAtomObj(int number);
    // Shared handle to atom `index`; negative indices count from the end (Python lists).
    // Throws out_of_range (IndexError in Python) outside -size <= index < size.
    shared_ptr<Atom> getAtomPtr(int index);
    ChargePoint getChargePointsObj(int number);
    void setCharge(int charge);
    double getCharge();
    long getSize();
    vector <Atom> getMoleculeVector();
    void setMultiplicity(int multiplicity);
    void setVDWRatio(double VDWratio);
    int getMultiplicity();
    double getVDWRatio();
    void normalizeCPs(int norm);
    vector< vector<string> > getMolecule(bool symbol = 0);
    vector< vector<string> > getChargePoints();
    Point getMassCenter();
    void spinMolecule(double angle, Vector3D spinVector);
    void spinMolecule(double angle, char axis);
    void translation(Vector3D traslationVector);
    void moveMassCenter(double x = 0.0, double y = 0.0, double z = 0.0);
    void moveTail(int atomNumber, double x = 0.0, double y = 0.0, double z= 0.0);
    double bondLength(int atomN1, int atomN2);
    double valenceAngle(int atomN1, int atomN2, int atomN3);
    double torsion(int atomN1, int atomN2, int atomN3, int atomN4);
    vector < vector <int> > getIRCBonds();
    vector < vector <int> > getIRCAngles();
    vector < vector <int> > getIRCDihedrals();
    Atom operator[](int index);
    iterator begin();
    iterator end();
    vector <Atom> moleculeList();
    void removeAtom(int atomNumber);
    void removeAtom(Atom atom);
    string toStr();
    bool operator==(Molecule mol);
    bool operator!=(Molecule mol);
    bool operator<(Molecule mol);
    bool operator>(Molecule mol);
    void removeElement(string element);
    Molecule copy();
    double getMolecularMass();
    void clear();    
    double RMSD(Molecule MOL2);
    void alignMolecule(char axis = 'x');
    void alignBond(int atom1, int atom2, char axis = 'x');
    // Reference-free Cartesian coordinates (B-40b): centre of mass at the origin, principal axes of
    // inertia with the longest extent on z, the middle on y, the shortest on x; returns the rotation R
    // (new = R * (old - centre of mass)).
    vector<vector<double>> standardOrientation();
    vector<vector<double>> alignFrame(int atom1, int atom2, int atom3, char axis = 'z', string plane = "xz");
    Eigen::Matrix3d getRotationMatrix(Eigen::Vector3d principalAxis, char mkAxis);

};

#endif /* Molecule_hh */
