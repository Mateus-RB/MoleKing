//   MoleKing //
//
//   File:        [Geometry.cpp]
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


#include "Geometry.hpp"

// Point class //

// B-33: spherical values handed to the user are rounded to 1e-10 (round half away from zero), so a
// point given as (2, 30, 45) in spherical coordinates is returned as (2, 30, 45), not 29.999999999999993.
static double round10(double v){
    return std::round(v * 1e10) / 1e10;
}

Point::Point(){};   // x = y = z = 0 (default member values)

Point::Point(double coord1, double coord2, double coord3, char typeCoord){
    this->setPoint(coord1, coord2, coord3, typeCoord);
};

void Point::setPoint(double coord1, double coord2, double coord3, char typeCoord){
    if (typeCoord == 'c'){
        this->x = coord1;
        this->y = coord2;
        this->z = coord3;
    } else {
        // (radius, polar angle, azimuthal angle) in degrees -> Cartesian
        vector<double> temp = SphericalCoords(coord1, coord2, coord3, 's').toCartesian();
        this->x = temp[0];
        this->y = temp[1];
        this->z = temp[2];
    };
};

Point::~Point(){};

bool Point::operator==(Point point2){
    return this->x == point2.x && this->y == point2.y && this->z == point2.z;
};

void Point::setCoords(vector <double> newValues, char typeCoord = 'c' /* 'c' for cartesian coordinates, 's' for spherical*/){
    if (newValues.size() != 3){
        // B-35: a shorter list made the code read memory past its end.
        throw invalid_argument("Point.setCoords: 3 coordinates expected, got " + to_string(newValues.size()) + ".");
    };
    this->setPoint(newValues[0], newValues[1], newValues[2], typeCoord);
};

void Point::setCoord(char coordName, double newValue){
    if (coordName == 'x'){
        this->x = newValue;
    } else if (coordName == 'y'){
        this->y = newValue;
    } else if (coordName == 'z'){
        this->z = newValue;
    } else if (coordName == 'r' || coordName == 't' || coordName == 'p'){
        // Change one spherical component: current (r, theta, phi), replace one, convert back.
        // unrounded values here: rounding is only for values returned to the user
        vector<double> s = SphericalCoords(this->x, this->y, this->z, 'c').toSpherical();
        int k = (coordName == 'r') ? 0 : (coordName == 't') ? 1 : 2;
        s[k] = newValue;
        this->setPoint(s[0], s[1], s[2], 's');
    } else {
        // Before: exit(EXIT_FAILURE), which closed the Python interpreter.
        throw invalid_argument(string("Unknown coordinate name '") + coordName + "'. Use x, y, z, r, t or p.");
    };
};

vector<double> Point::getCoords(char typeCoord = 'c'){
    if (typeCoord == 'c'){
        return vector <double> {this->x, this->y, this->z};
    } else {
        vector<double> s = SphericalCoords(this->x, this->y, this->z, 'c').toSpherical();
        return vector<double> {round10(s[0]), round10(s[1]), round10(s[2])};
    };
};

void Point::translation(Vector3D translationVector){
    // Before: a 4x4 matrix product per point; a translation is just an addition.
    this->x += translationVector.axisValue('i');
    this->y += translationVector.axisValue('j');
    this->z += translationVector.axisValue('k');
};


void Point::rotationVector(double angle, Vector3D unitVector){
    // Rotation by angle (degrees) about the unit axis u (Rodrigues formula), same matrix as before,
    // written with plain doubles instead of building Matrix objects.
    angle = M_PI * angle / 180;
    double ux = unitVector.axisValue('i');
    double uy = unitVector.axisValue('j');
    double uz = unitVector.axisValue('k');
    double c = cos(angle), s = sin(angle), t = 1.0 - c;

    double newX = (c + ux*ux*t) * this->x + (ux*uy*t - uz*s) * this->y + (ux*uz*t + uy*s) * this->z;
    double newY = (uy*ux*t + uz*s) * this->x + (c + uy*uy*t) * this->y + (uy*uz*t - ux*s) * this->z;
    double newZ = (uz*ux*t - uy*s) * this->x + (uz*uy*t + ux*s) * this->y + (c + uz*uz*t) * this->z;
    this->x = newX;
    this->y = newY;
    this->z = newZ;
}

string Point::toStr(char spaceType){
    string temp = "Coords in ";
    if (spaceType == 'c'){
        temp = temp + "Cartesian Space (x, y, z): ";
        temp = temp + "(" + to_string(this->x) + ", " + to_string(this->y) + ", " + to_string(this->z) + ")";
    } else {
        vector<double> s = this->getCoords('s');
        temp = temp + "Spherical Space: (Radius, Polar Angle, Azimuthal Angle)";
        temp = temp + "(" + to_string(s[0]) + ", " + to_string(s[1]) + ", " + to_string(s[2]) + ")";
    };
    return temp;
};

// SphericalCoords class //

SphericalCoords::SphericalCoords(double coord1/*x or radius*/, double coord2/*y or tetha*/, double coord3/*z or phi*/, char spaceType = 'c'/* 'c' for cartesian ou 's' for spherical*/){
    if (spaceType == 'c'){
        this->x = coord1;
        this->y = coord2;
        this->z = coord3;
    } else {
        this->radius = coord1;
        this->tetha =  coord2;
        this->phi = coord3;
    };
};

SphericalCoords::~SphericalCoords(){
    this->x = 0.0;
    this->y = 0.0;
    this->z = 0.0;
    this->radius = 0.0;
    this->tetha = 0.0;
    this->phi = 0.0;
};

vector <double> SphericalCoords::toCartesian(){
    SphericalCoords s = *this;
    s.x = s.radius * sin(M_PI * s.tetha / 180) * cos(M_PI * s.phi / 180);
    s.y = s.radius * sin(M_PI * s.tetha / 180) * sin(M_PI * s.phi / 180);
    s.z = s.radius * cos(M_PI * s.tetha / 180);
    return vector <double> {s.x, s.y, s.z};
};

vector <double> SphericalCoords::toSpherical(){
    SphericalCoords c = *this;
    c.radius = sqrt(pow(c.x, 2) + pow(c.y, 2) + pow(c.z, 2));
    if (c.radius == 0){
        return vector <double> {0, 0, 0};
    }
    c.tetha = acos(c.z/c.radius) * 180 / M_PI;
    // Azimuth in [0, 360): atan2 keeps the sign of y (acos(x/sqrt(x^2+y^2)) folded y<0 onto y>0).
    // Same value as before for y >= 0; atan2(0, 0) = 0 on the z axis, as before.
    c.phi = atan2(c.y, c.x) * 180 / M_PI;
    if (c.phi < 0){
        c.phi += 360.0;
    };
    return vector <double> {c.radius, c.tetha, c.phi};
};

// StraightSegment class //

StraightSegment::StraightSegment(Point a, Point b){
    this->a = a;
    this->b = b;
    this->calcAbs();
};

double StraightSegment::getValue(){
    return this->absValue;
};

vector <Point> StraightSegment::getPoints(){
    return vector <Point> {this->a, this->b};
};

void StraightSegment::calcAbs(){
    this->absValue = Vector3D(this->a.getCoords(), this->b.getCoords()).magnitude();
};

void StraightSegment::stretchNcontract(double increment, char freezePoint){
    double factor = (this->absValue + increment)/this->absValue;
    vector<double> oldA = this->a.getCoords();
    vector<double> oldB = this->b.getCoords();
    if (freezePoint == 'a'){
        Vector3D vec = Vector3D(oldB, oldA);
        vec = vec * factor;
        vector <double> vTrans = vec.getVector();
        this->a = Point(oldA[0], oldA[1],oldA[2]);
        this->b = Point(vTrans[0]+oldA[0], vTrans[1]+oldA[1], vTrans[2]+oldA[2]);
        this->calcAbs();
    } else if (freezePoint == 'b'){
        Vector3D vec = Vector3D(oldA, oldB);
        vec = vec * factor;
        vector <double> vTrans = vec.getVector();
        this->a = Point(vTrans[0]+oldB[0], vTrans[1]+oldB[1], vTrans[2]+oldB[2]);
        this->b = Point(oldB[0], oldB[1], oldB[2]);
        this->calcAbs();
    } else{
        cout << "stretchNcontract method of StraightSegment." << endl;
        exit(0);
    }
};

// Angle class //

Angle::Angle(Point a, Point b, Point c){
    this->a = a;
    this->b = b;
    this->c = c;
    this->calcAbs();
};

void Angle::calcAbs(){
    Vector3D r1 = Vector3D(this->a.getCoords(), this->b.getCoords());
    Vector3D r2 = Vector3D(this->c.getCoords(), this->b.getCoords());
    this->absValue = r1.angle(r2);
};

double Angle::getValue(){
    return this->absValue;
};

vector <Point> Angle::getPoints(){
    return vector <Point> {this->a, this->b, this->c};
};

void Angle::increaseNdecrease(double increment, char freezePoint){
    Vector3D r1 = Vector3D(this->a.getCoords(), this->b.getCoords());
    Vector3D r2 = Vector3D(this->c.getCoords(), this->b.getCoords());
    Vector3D norm = r1.crossProduct(r2);
    if (freezePoint == 'a'){
        this->a.rotationVector(this->absValue, norm);
    } else {
        this->c.rotationVector(this->absValue, norm);
    }
    this->calcAbs();
};

// Torsion class //

Torsion::Torsion(Point a, Point b, Point c, Point d){
    this->a = a;
    this->b = b;
    this->c = c;
    this->d = d;
    this->calcAbs();
};

void Torsion::calcAbs(){
    Vector3D r1 = Vector3D(this->b.getCoords(), this->a.getCoords());
    Vector3D r2 = Vector3D(this->b.getCoords(), this->c.getCoords());
    Vector3D r3 = Vector3D(this->c.getCoords(), this->d.getCoords());
    Vector3D semi_normal1 = r1.crossProduct(r2) / sin(r1.angle(r2, 'r'));
    Vector3D semi_normal2 = r3.crossProduct(r2) / sin(r3.angle(r2, 'r'));
    double angleD = semi_normal1.angle(semi_normal2);
    double signal_ = semi_normal1.dotProduct(r3);
    int signal;
    if (signal_ > 0){
        signal = 1;
    } else {
        signal = -1;
    };
    this->absValue = signal * angleD;
};

double Torsion::getValue(){
    return this->absValue;
};

vector <Point> Torsion::getPoints(){
    return vector <Point> {this->a, this->b, this->c, this->d};
};

void Torsion::increaseNdecrease(double increment, vector <char> freezePoints){
    Vector3D r = Vector3D(this->b.getCoords(), this->c.getCoords());
    vector <char> opt1 = {'a', 'b', 'c'};
    if (freezePoints == opt1){
        this->d.rotationVector(this->absValue+increment, r);
    } else {
        this->a.rotationVector(this->absValue+increment, r);
    };
    this->calcAbs();
};

