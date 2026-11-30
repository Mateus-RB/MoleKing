//   MoleKing //
//
//   File:        [Molecule.cpp]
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

#include "Molecule.hpp"


double Molecule::angleToSpinInAref(int ref, char axisName){
    vector <double> cart = this->molecule[ref]->getPos();
    if (axisName == 'x'){
        Point victor = Point(cart[0], cart[1], cart[2], 'c');
        Point victorDoidera = Point(cart[0], cart[1], cart[2], 'c');
        Vector3D xAxis = Vector3D({1.0, 0.0, 0.0}, {0.0, 0.0, 0.0});
        victorDoidera.rotationVector(180, xAxis);
        Vector3D victores = Vector3D(victor.getCoords('c'), victorDoidera.getCoords('c'));
        double linhaDaLoucura = victores.magnitude();
        double raioVictoral = linhaDaLoucura/2;
        double xDaLoucura = -1 *(sqrt(pow(raioVictoral, 2) - pow(victorDoidera.getCoords('c')[2],2)) - victorDoidera.getCoords('c')[0]);
        Point centroDaLoucura = Point(xDaLoucura, victor.getCoords('c')[2], 0.0, 'c');
        Vector3D  sonOfVictor = Vector3D(victor.getCoords('c'), centroDaLoucura.getCoords('c'));
        double xTombado = raioVictoral + xDaLoucura;
        Vector3D sonOfZ = Vector3D( {xTombado , victor.getCoords('c')[1], 0.0} , centroDaLoucura.getCoords('c'));
        double anguloDaLoucura = sonOfVictor.angle(sonOfZ);
        return anguloDaLoucura;
    } 
    else 
    {
        Point victor = Point(cart[0], cart[1], cart[2], 'c');
        Point victorDoidera = Point(cart[0], cart[1], cart[2], 'c');
        Vector3D yAxis = Vector3D({0.0, 1.0, 0.0}, {0.0, 0.0, 0.0});
        victorDoidera.rotationVector(180, yAxis);
        // cout << "Victor: " << victor.getCoords('c')[0] << " " << victor.getCoords('c')[1] << " " << victor.getCoords('c')[2] << endl;
        // cout << "VictorDoidera: " << victorDoidera.getCoords('c')[0] << " " << victorDoidera.getCoords('c')[1] << " " << victorDoidera.getCoords('c')[2] << endl;

        Vector3D victores = Vector3D(victor.getCoords('c'), victorDoidera.getCoords('c'));
        double linhaDaLoucura = victores.magnitude();
        // cout << "Linha da Loucura: " << linhaDaLoucura << endl;

        double raioVictoral = linhaDaLoucura/2;
        cout << "RaioVictoral: " << raioVictoral << endl;
        cout << "VictorDoidera_X: " << victorDoidera.getCoords('c')[0] << endl;
        cout << "VictorDoidera_Y: " << victorDoidera.getCoords('c')[1] << endl;
        cout << "VictorDoidera_Z: " << victorDoidera.getCoords('c')[2] << endl;
        cout << pow(2,2) << endl;
        double yDaLoucura = -1 *(sqrt(pow(raioVictoral, 2) - pow(victorDoidera.getCoords('c')[2],2)) - victorDoidera.getCoords('c')[0]);
        cout << "Y da Loucura: " << yDaLoucura << endl;



        Point centroDaLoucura = Point(victor.getCoords('c')[0], yDaLoucura, 0.0, 'c');
        Vector3D sonOfVictor = Vector3D(victor.getCoords('c'), centroDaLoucura.getCoords('c'));
        double yTombado = raioVictoral + yDaLoucura;
        Vector3D sonOfZ = Vector3D( {victor.getCoords('c')[0] , yTombado, 0.0} , centroDaLoucura.getCoords('c'));
        double anguloDaLoucura = sonOfVictor.angle(sonOfZ);
        return anguloDaLoucura;
    };
};

void Molecule::getBonds(){
    // Atoms i and j are bonded when distance <= VDWRatio * (r_i + r_j).
    // Coordinates and scaled radii are copied once into plain arrays, and squared
    // distances are compared with squared cut-offs (no sqrt, no copies inside the pair loop).
    const PeriodicTable& table = PeriodicTable::shared();
    int n = (int) this->molecule.size();
    vector<double> x(n), y(n), z(n), r(n);
    for (int i = 0; i < n; i++){
        x[i] = this->molecule[i]->getX();
        y[i] = this->molecule[i]->getY();
        z[i] = this->molecule[i]->getZ();
        r[i] = this->VDWRatio * table.getCovalentRadii(this->molecule[i]->getAtomicSymbol());
    };
    for (int i = 0; i < n; i++){
        for (int j = i + 1; j < n; j++){
            double dx = x[i] - x[j], dy = y[i] - y[j], dz = z[i] - z[j];
            double cutoff = r[i] + r[j];
            if (dx*dx + dy*dy + dz*dz <= cutoff*cutoff){
                this->bonds.push_back(vector <int> {i, j});
            };
        };
    };
};

void Molecule::getAngles(){
    // Two bonds sharing one atom define an angle; the shared atom is in the middle.
    for (int i = 0; i < (int) bonds.size(); i++){
        int atom1 = this->bonds[i][0];
        int atom2 = this->bonds[i][1];
        for (int j = i; j < (int) this->bonds.size(); j++){
            int atom3 = this->bonds[j][0];
            int atom4 = this->bonds[j][1];
            if (atom1 == atom3){
                if (atom2 != atom4){
                    this->angles.push_back(vector <int> {atom2, atom1, atom4});
                };
            } else if (atom1 == atom4){
                if (atom2 != atom3){
                    this->angles.push_back(vector <int> {atom2, atom1, atom3});
                };
            } else if (atom2 == atom3){
                if (atom1 != atom4){
                    this->angles.push_back(vector <int> {atom1, atom2, atom4});
                };
            } else if (atom2 == atom4){
                if (atom1 != atom3){
                    this->angles.push_back(vector <int> {atom1, atom2, atom3});
                };
            };
        };
    };
};

vector <Atom> Molecule::getMoleculeVector(){
    return this->moleculeList();   // copies of the atoms
};

void Molecule::getDihedrals(){
    // Two angles sharing a bond (different central atoms) define a dihedral.
    for (int i = 0; i < (int) this->angles.size(); i++){
        int atom1 = this->angles[i][0];
        int atom2 = this->angles[i][1];
        int atom3 = this->angles[i][2];
        for (int j = i; j < (int) this->angles.size(); j++){
            int atom4 = this->angles[j][0];
            int atom5 = this->angles[j][1];
            int atom6 = this->angles[j][2];
            if (atom2 != atom5){
                if (atom2 == atom4 && atom5 == atom3){
                    dihedrals.push_back(vector <int> {atom1, atom2, atom3, atom6});
                } else if (atom2 == atom4 && atom5 == atom1){
                    dihedrals.push_back(vector <int> {atom3, atom2, atom1, atom6});
                } else if (atom2 == atom6 && atom5 == atom3){
                    dihedrals.push_back(vector <int> {atom1, atom2, atom3, atom4});
                } else if (atom2 == atom6 && atom5 == atom1){
                    dihedrals.push_back(vector <int> {atom3, atom2, atom1, atom4});
                };
            };
        };
    };
};

vector<double> Molecule::minNmaxValue(vector <double> v){
    vector<double> minMAX(2);
    minMAX.at(0) = v.at(0);
    minMAX.at(1) = v.at(0);
    for(int i = 1; i < (int) v.size(); i++){
        if(v.at(i) < minMAX.at(0)){
            minMAX.at(0) = v.at(i);
        };
        if(v.at(i) > minMAX.at(1)){
            minMAX.at(1) = v.at(i);
        };
    };
    return minMAX;
};

Molecule::Molecule(){
    this->molecule = AtomList();
    this->multiplicity = 1;
    this->VDWRatio = 1.3;
    this->charge = 0;
};

Molecule::Molecule(const Molecule& other)
    : VDWRatio(other.VDWRatio), chargePoint(other.chargePoint), bonds(other.bonds), angles(other.angles),
      dihedrals(other.dihedrals), multiplicity(other.multiplicity), charge(other.charge), zmatrix(other.zmatrix){
    // Deep copy: new Atom objects with the same values, so editing the copy never touches the original.
    for (const auto& atom : other.molecule){
        this->molecule.push_back(make_shared<Atom>(*atom));
    };
};

Molecule& Molecule::operator=(const Molecule& other){
    if (this != &other){
        this->VDWRatio = other.VDWRatio;
        this->chargePoint = other.chargePoint;
        this->bonds = other.bonds;
        this->angles = other.angles;
        this->dihedrals = other.dihedrals;
        this->multiplicity = other.multiplicity;
        this->charge = other.charge;
        this->zmatrix = other.zmatrix;
        this->molecule.clear();
        for (const auto& atom : other.molecule){
            this->molecule.push_back(make_shared<Atom>(*atom));   // deep copy of each atom
        };
    };
    return *this;
};

Molecule::~Molecule(){
    molecule.clear();
    chargePoint.clear();
    bonds.clear();
    angles.clear();
    dihedrals.clear();
    multiplicity = 0;
    charge = 0;
};

double Molecule::RMSD(Molecule MOL2)
{   

    if (this->molecule.size() != MOL2.molecule.size()){
        throw invalid_argument("RMSD: the molecules have different numbers of atoms (" + to_string(this->molecule.size()) + " and " + to_string(MOL2.molecule.size()) + ").");
    };

    //move both mass centers to the origin

    this->moveMassCenter(0.0, 0.0, 0.0);
    MOL2.moveMassCenter(0.0, 0.0, 0.0);

    double rmsd = 0.0;
    for (int i = 0; i < (int) this->molecule.size(); i++)
    {
        rmsd += pow(this->molecule[i]->getPos()[0] - MOL2.getAtomObj(i).getPos()[0], 2);
        rmsd += pow(this->molecule[i]->getPos()[1] - MOL2.getAtomObj(i).getPos()[1], 2);
        rmsd += pow(this->molecule[i]->getPos()[2] - MOL2.getAtomObj(i).getPos()[2], 2);
    }
    return sqrt(rmsd / this->molecule.size());
}

void Molecule::addChargePoints(double xPos, double yPos, double zPos, double charge){
    ChargePoint cp(xPos, yPos, zPos, charge);
    this->chargePoint.push_back(cp);
};

void Molecule::addChargePoints(ChargePoint cp){
    this->chargePoint.push_back(cp);
};

void Molecule::addAtom(string atomSymbol, double xPos, double yPos, double zPos, double atomicCharge, bool freezeCode_){
    this->molecule.push_back(make_shared<Atom>(atomSymbol, xPos, yPos, zPos, atomicCharge, freezeCode_));
    this->clearTopology();
};

void Molecule::addAtom(int atomNumber, double xPos, double yPos, double zPos, double atomicCharge, bool freezeCode_){
    this->molecule.push_back(make_shared<Atom>(atomNumber, xPos, yPos, zPos, atomicCharge, freezeCode_));
    this->clearTopology();
};

void Molecule::addAtom(Atom atom){
    this->molecule.push_back(make_shared<Atom>(atom));   // stores a copy of the given atom
    this->clearTopology();
};

vector <string> Molecule::getAtom(int number, bool symbol){
    vector<string> atomString(4);
    Atom atom = *this->molecule.at(number-1);

    if(symbol == 0){
        atomString.at(0) = to_string(atom.getAtomicNumber());
    }else{
        atomString.at(0) = atom.getAtomicSymbol();
    };

    atomString.at(1) = to_string(atom.getX());
    atomString.at(2) = to_string(atom.getY());
    atomString.at(3) = to_string(atom.getZ());

    return atomString;
};

Atom& Molecule::getAtomObj(int number){
    return *this->molecule.at(number);   // .at(): out_of_range instead of reading past the end
}

shared_ptr<Atom> Molecule::getAtomPtr(int index){
    int size = (int) this->molecule.size();
    if (index < 0){
        index += size;   // -1 -> last atom, as in Python lists
    };
    if (index < 0 || index >= size){
        throw out_of_range("Atom index out of range (molecule has " + to_string(size) + " atoms).");
    };
    return this->molecule[index];
}

ChargePoint Molecule::getChargePointsObj(int number){
    return this->chargePoint.at(number);
}

void Molecule::setVDWRatio(double VDWratio){
    this->VDWRatio = VDWratio;
    this->doIRC();
};

void Molecule::setCharge(int charge){
    this->charge = charge;
};

double Molecule::getCharge(){
    return this->charge;
};

void Molecule::setMultiplicity(int multiplicity){
    this->multiplicity = multiplicity;
};

int Molecule::getMultiplicity(){
    return this->multiplicity;
};

double Molecule::getVDWRatio(){
    return this->VDWRatio;
};

vector< vector<string> > Molecule::getMolecule(bool symbol){
    vector< vector<string> > moleculeString;
    for (int i = 1; i < (int) this->molecule.size()+1; i++){
        vector <string> atom = this->getAtom(i, symbol);
        moleculeString.push_back(atom);
    };
    return moleculeString;
};

vector< vector<string> > Molecule::getChargePoints(){
    vector< vector<string> > cps;
    for (int i=0; i < (int) this->chargePoint.size(); i++){
        vector<string> cp(4);
        cp.at(0) = to_string(this->chargePoint.at(i).getX());
        cp.at(1) = to_string(this->chargePoint.at(i).getY());
        cp.at(2) = to_string(this->chargePoint.at(i).getZ());
        cp.at(3) = to_string(this->chargePoint.at(i).getCharge());
        cps.push_back(cp);
    };
    return cps;
};

long Molecule::getSize(){
    return this->molecule.size();
};

void Molecule::normalizeCPs(int norm){
    for (int i=0; i < (int) this->chargePoint.size(); i++){
        double charge = this->chargePoint.at(i).getCharge();
        this->chargePoint.at(i).setCharge(charge/norm);
    };
};

Point Molecule::getMassCenter(){
    vector <double> massVector;
    vector <double> coordX;
    vector <double> coordY;
    vector <double> coordZ;
    for (int i = 0; i < (int) this->molecule.size(); i++){
        massVector.push_back(this->molecule.at(i)->getAtomicMass());
        coordX.push_back(this->molecule.at(i)->getX());
        coordY.push_back(this->molecule.at(i)->getY());
        coordZ.push_back(this->molecule.at(i)->getZ());
    };
    Point temp = MassCenter(massVector, coordX, coordY, coordZ).getMassCenter();
    
    // Truncates temp coordinates to 6 decimal places
    vector<double> truncatedCoords(3);
    truncatedCoords[0] = floor(temp.getCoords('c')[0] * 1e6) / 1e6;
    truncatedCoords[1] = floor(temp.getCoords('c')[1] * 1e6) / 1e6;
    truncatedCoords[2] = floor(temp.getCoords('c')[2] * 1e6) / 1e6;
    temp = Point(truncatedCoords[0], truncatedCoords[1], truncatedCoords[2], 'c');

    return temp;
};

void Molecule::spinMolecule(double angle, Vector3D spinVector){
    for (int i = 0; i < (int) this->molecule.size(); i++){
        this->molecule[i]->rotationAxis(angle, spinVector);
    };
    if (this->chargePoint.size() != 0){
        for (int i = 0; i < (int) this->chargePoint.size(); i++){
            this->chargePoint[i].rotationAxis(angle, spinVector);
        };
    };
};

void Molecule::spinMolecule(double angle, char axis){
    if (axis == 'x') {
        Vector3D spinVector = Vector3D({1.0, 0.0, 0.0}, {0.0, 0.0, 0.0});
        this->spinMolecule(angle , spinVector);
    } else if (axis == 'y'){
        Vector3D spinVector = Vector3D({0.0, 1.0, 0.0}, {0.0, 0.0, 0.0});
        this->spinMolecule(angle , spinVector);
    } else {
        Vector3D spinVector = Vector3D({0.0, 0.0, 1.0}, {0.0, 0.0, 0.0});
        this->spinMolecule(angle , spinVector);
    };
};

void Molecule::translation(Vector3D traslationVector){
    for(int i = 0; i < (int) this->molecule.size(); i++){
        this->molecule.at(i)->translation(traslationVector);
    };
    if (this->chargePoint.size() != 0){
        for(int i = 0; i < (int) this->chargePoint.size(); i++){
            this->chargePoint.at(i).translation(traslationVector);
        };
    };
};

void Molecule::moveMassCenter(double x, double y, double z){
    Vector3D traslationVector = Vector3D({x, y, z}, this->getMassCenter().getCoords('c'));
    this->translation(traslationVector);
};

void Molecule::moveTail(int atomNumber, double x, double y, double z){
    Vector3D traslationVector = Vector3D({x, y, z}, this->molecule.at(atomNumber)->getPos());
    this->translation(traslationVector);
};

Vector3D Molecule::unitVector(Vector3D vector)
{
    double magnitude = vector.magnitude();
    return Vector3D({vector.getVector()[0]/magnitude, vector.getVector()[1]/magnitude, vector.getVector()[2]/magnitude}, {0.0, 0.0, 0.0});
}

// Atom indices are checked with .at() (IndexError in Python instead of reading past the end).
double Molecule::bondLength(int atomN1, int atomN2){
    Vector3D bond = Vector3D(this->molecule.at(atomN1)->getPos(), this->molecule.at(atomN2)->getPos());
    return bond.magnitude();
};

double Molecule::valenceAngle(int atomN1, int atomN2, int atomN3){
    Vector3D bond1 = Vector3D(this->molecule.at(atomN1)->getPos(), this->molecule.at(atomN2)->getPos());
    Vector3D bond2 = Vector3D(this->molecule.at(atomN3)->getPos(), this->molecule.at(atomN2)->getPos());
    return bond1.angle(bond2);
};

double Molecule::torsion(int atomN1, int atomN2, int atomN3, int atomN4){
    Vector3D bond1 = Vector3D(this->molecule.at(atomN2)->getPos(), this->molecule.at(atomN1)->getPos());
    Vector3D bond2 = Vector3D(this->molecule.at(atomN2)->getPos(), this->molecule.at(atomN3)->getPos());
    Vector3D bond3 = Vector3D(this->molecule.at(atomN3)->getPos(), this->molecule.at(atomN4)->getPos());
    Vector3D semi_normal1 = bond1.crossProduct(bond2) / sin(bond1.angle(bond2, 'r'));
    Vector3D semi_normal2 = bond3.crossProduct(bond2) / sin(bond3.angle(bond2, 'r'));
    double angleD = semi_normal1.angle(semi_normal2);
    double signal_ = semi_normal1.dotProduct(bond3);
    int signal;
    if (signal_ > 0){
        signal = 1;
    } else {
        signal = -1;
    };
    return signal * angleD;
};

void Molecule::toXYZ(string fileName){

    if (fileName.substr(fileName.find_last_of(".") + 1) != "xyz"){
        fileName = fileName.substr(0, fileName.find_last_of(".")) + ".xyz";
    };

    ofstream file;
    file.open(fileName);
    file << this->molecule.size() << endl;
    file << "XYZ file generated by MoleKing!" << endl;
    for (int i = 0; i < static_cast<int>(this->molecule.size()); i++){
        file << std::left << std::setw(5) << this->molecule[i]->getAtomicSymbol() << " "
             << std::fixed << std::setw(12) << this->molecule[i]->getX()
             << std::setw(12) << this->molecule[i]->getY()
             << std::setw(12) << this->molecule[i]->getZ() << std::endl;
    }
    file.close();
}

string toLower(const std::string& str) {
    std::string result = str;
    std::transform(result.begin(), result.end(), result.begin(), ::tolower);
    return result;
}

// Field components in scientific notation, 8 decimals: " 1.00000000e-04 0.00000000e+00 ..."
static string formatField(const vector<double>& EField)
{
    ostringstream out;
    out << scientific << setprecision(8);
    for (double component : EField)
    {
        out << " " << component;
    }
    return out.str();
}

void Molecule::toGJF(string fileName, string method, string basis, string addKeywords, string midKeywords, string endKeywords, int charge, int multiplicity, bool zmatrix, vector<double> EField, vector<int> bondFixer, int modHF, int mem, int procs)
{
    // bondFixer: empty, or 2 or 3 different atom indices (0-based) inside the molecule.
    // With 3 atoms [a, b, c] the Z-matrix starts a, b, c: Gaussian then puts a at the origin,
    // b on +z and c in the xz plane (x > 0), the same frame as alignFrame(a, b, c, 'z', "xz").
    if (bondFixer.size() == 1 || bondFixer.size() > 3)
    {
        throw invalid_argument("bondFixer must be empty or have 2 or 3 atom indices.");
    }
    if (bondFixer.size() >= 2)
    {
        for (int index : bondFixer)
        {
            if (index < 0 || index >= (int) this->molecule.size())
            {
                throw invalid_argument("bondFixer index " + to_string(index) + " is outside the molecule (0 to " + to_string(this->molecule.size() - 1) + ").");
            }
        }
        for (int i = 0; i < (int) bondFixer.size(); i++)
        {
            for (int j = i + 1; j < (int) bondFixer.size(); j++)
            {
                if (bondFixer[i] == bondFixer[j])
                {
                    throw invalid_argument("bondFixer must contain different atoms.");
                }
            }
        }
        cout << "WARNING in Molecule::toGJF: Attention, if you used Molecule::alignMolecule before, now it will be oriented in z-axis." << endl;
    }

    // EField: empty, or the three components x, y, z.
    if (EField.size() != 0 && EField.size() != 3)
    {
        throw invalid_argument("EField must be empty or have 3 components (x, y, z).");
    }

    // Write from a copy: the Z-matrix branch reorders atoms and charge/multiplicity are overwritten.
    Molecule work = *this;
    work.writeGJF(fileName, method, basis, addKeywords, midKeywords, endKeywords, charge, multiplicity, zmatrix, EField, bondFixer, modHF, mem, procs);
}

void Molecule::writeGJF(string fileName, string method, string basis, string addKeywords, string midKeywords, string endKeywords, int charge, int multiplicity, bool zmatrix, vector<double> EField, vector<int> bondFixer, int modHF, int mem, int procs)
{
    auto extension = fileName.substr(fileName.find_last_of(".") + 1);
    if (extension != "gjf" && extension != "com") {
        fileName = fileName.substr(0, fileName.find_last_of(".")) + ".gjf";
    }

    if (modHF < -1 || modHF > 100)
    {
        throw invalid_argument("modHF must be between 0 and 100.");
    }
    else if (modHF >= 0)
    {
        const int dftExchange = (100 - modHF) * 100;
        const int hfExchange = modHF * 100;

        ostringstream iop;
        iop << " IOP(3/76="
            << setfill('0') << setw(5) << dftExchange
            << setfill('0') << setw(5) << hfExchange
            << ")";

        const string normalizedMethod = toLower(method);
        if (normalizedMethod == "b3lyp"
            || normalizedMethod == "rb3lyp"
            || normalizedMethod == "ub3lyp")
        {
            iop << " IOP(3/77=0900010000)";
        }

        addKeywords += iop.str();
    }


    if ( (this->chargePoint.size() == 0) && (midKeywords != ""))
    {
        throw invalid_argument("Please, just use midKeywords if you have charge points, polarizability and electric field.");
    }
    
    if ( (EField.size() > 0) && (toLower(addKeywords).find(toLower("polar")) == string::npos) && (midKeywords != ""))
    {
        throw invalid_argument("Please, just use midKeywords if you have charge points, polarizability and electric field.");
    }

    // Field in Cartesian or Z-matrix input: with NoSymm (added below) Gaussian applies it in the
    // input orientation and keeps that frame during optimisations (checked with g16, backlog item 4).
    if (EField.size() > 0) {
        if (toLower(addKeywords).find(toLower("Field=Read")) == string::npos)
        {
            addKeywords += " Field=Read";
        }

        // Keep the input orientation so the field direction is the one written in the file.
        string lowerKeywords = toLower(addKeywords);
        if (lowerKeywords.find("nosymm") == string::npos && lowerKeywords.find("symmetry=none") == string::npos)
        {
            addKeywords += " NoSymm";
        }
    }
        
    if (charge != 0){
        this->charge = charge;
    };

    if (multiplicity != 1){
        this->multiplicity = multiplicity;
    };

    if (this->chargePoint.size() != 0){
        if (addKeywords.find("charge") == string::npos) {
            addKeywords = addKeywords + " charge";
        }
    }

    ofstream file;
    file.open(fileName);
    file << "%nprocshared=" << procs << endl;
    file << "%mem=" << mem << "GB" << endl;
    file << "%chk=" << fileName.substr(0, fileName.find_last_of(".")) << ".chk" << endl;
    file << "#p " << method << "/" << basis << " " << addKeywords << endl << endl;
    file << "Gaussian job generated by MoleKing!" << endl << endl;
    file << this->charge << " " << this->multiplicity << endl;

    if (!zmatrix)
    {
        for (int i = 0; i < static_cast<int>(this->molecule.size()); i++){
            file << left << setw(5) << this->molecule[i]->getAtomicSymbol() << " "
                << fixed << setw(12) << this->molecule[i]->getX()
                << setw(12) << this->molecule[i]->getY()
                << setw(12) << this->molecule[i]->getZ() << endl;
        }
    }
    
    else 
    {   
        this->reorderMolecule(bondFixer);   // Z-matrix rows only need the atom order, not bonds/angles
        int sizeMolecule = this->molecule.size();

        if (sizeMolecule > 0)
        {   
            file << left << setw(5) << this->molecule[0]->getAtomicSymbol() << endl;

            if (sizeMolecule > 1)
            {   
                file << left << setw(5) <<  this->molecule[1]->getAtomicSymbol() << " "
                << fixed << setw(5) << "1" << " "
                << fixed << setw(15) << to_string(this->bondLength(0, 1)) << endl;

                if (sizeMolecule > 2)
                {      
                    file << left << setw(5) << this->molecule[2]->getAtomicSymbol() << " "
                    << fixed << setw(5) << "1" << " "
                    << fixed << setw(15) << to_string(this->bondLength(0, 2)) << " "
                    << fixed << setw(5) << "2" << " "
                    << fixed << setw(15) << to_string(this->valenceAngle(1, 0, 2)) << endl;

                    if (sizeMolecule > 3)
                    {
                        for (int i = 3; (int) i < sizeMolecule; i++)
                        {   
                            file << left << setw(5) << this->molecule[i]->getAtomicSymbol() << " "
                            << fixed << setw(5) << to_string(i-2) << " "
                            << fixed << setw(15) << to_string(this->bondLength(i-3,i)) << " "
                            << fixed << setw(5) << to_string(i-1) << " "
                            << fixed << setw(15) << to_string(this->valenceAngle(i, i-3, i-2)) << " "
                            << fixed << setw(5) << to_string(i) << " "
                            << fixed << setw(15) << to_string(this->torsion(i, i-3, i-2,i-1)) << endl;
                        }
                    }
                }
            }
        }
    };
    
    if (this->chargePoint.size() != 0)
    {   
        if ( (EField.size() > 0) && (toLower(addKeywords).find("polar") != string::npos) && (midKeywords != ""))
        {
            file << endl << " " << midKeywords << endl << endl;

            for (int i = 0; i < static_cast<int>(this->chargePoint.size()); i++){
                file << " " <<fixed << setw(12) << this->chargePoint[i].getX()
                    << " " <<fixed << setw(12) << this->chargePoint[i].getY()
                    << " " <<fixed << setw(12) << this->chargePoint[i].getZ() 
                    << " " <<fixed << setw(12) << this->chargePoint[i].getCharge() << endl;
            }

            endKeywords += formatField(EField);
            file << endl << " " << endKeywords << endl;
        }

        else if ( (EField.size() == 0) && (toLower(addKeywords).find("polar") != string::npos) && (midKeywords != ""))
        {
            file << endl << " " << midKeywords << endl << endl;

            for (int i = 0; i < static_cast<int>(this->chargePoint.size()); i++){
                file << " " <<fixed << setw(12) << this->chargePoint[i].getX()
                    << " " <<fixed << setw(12) << this->chargePoint[i].getY()
                    << " " <<fixed << setw(12) << this->chargePoint[i].getZ() 
                    << " " <<fixed << setw(12) << this->chargePoint[i].getCharge() << endl;
            }

            endKeywords += " ";
            file << endl << " " << endKeywords << endl;
        }

        else 
        {
            
            file << endl;

            for (int i = 0; i < static_cast<int>(this->chargePoint.size()); i++)
            {
                file << " " <<fixed << setw(12) << this->chargePoint[i].getX()
                    << " " <<fixed << setw(12) << this->chargePoint[i].getY()
                    << " " <<fixed << setw(12) << this->chargePoint[i].getZ() 
                    << " " <<fixed << setw(12) << this->chargePoint[i].getCharge() << endl;
            }

            if (endKeywords != "")
            {
                if (EField.size() > 0)
                {   
                    endKeywords += formatField(EField);
                    file << endl << " " << endKeywords << endl;
                }
                else
                {
                    file << endl << " " << endKeywords << endl;
                }
            }
            else
            {
                if (EField.size() > 0)
                {
                    endKeywords += formatField(EField);
                    file << endl << " " << endKeywords << endl;
                }
                else
                {
                    file << endl;
                }
            }
        }
    }
    else
    {   
        if(EField.size() > 0)
        {
            endKeywords += formatField(EField);
            file << endl << " " << endKeywords << endl;
        }
        else
        {
            file << endl << " " << endKeywords << endl;
        }
    }

    file << endl;    
    file.close();
}

void Molecule::alignMolecule(char axis){

    Eigen::MatrixXd coords(this->molecule.size(), 3);

    for (size_t i = 0; i < this->molecule.size(); ++i)
    {
        coords.row(i) = Eigen::Vector3d(this->molecule[i]->getX(), this->molecule[i]->getY(), this->molecule[i]->getZ());
    }

    //perform PCA

    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(coords.transpose() * coords);
    Eigen::MatrixXd principalAxis = solver.eigenvectors().col(2);  // The principal axis is the eigenvector with the largest eigenvalue
    Eigen::Matrix3d rotationMatrix = Molecule::getRotationMatrix(principalAxis, axis);

    for (size_t i = 0; i < this->molecule.size(); ++i)
    {
        Eigen::Vector3d pos = Eigen::Vector3d(this->molecule[i]->getX(), this->molecule[i]->getY(), this->molecule[i]->getZ());
        pos = rotationMatrix * pos;
        this->molecule[i]->setX(pos(0));
        this->molecule[i]->setY(pos(1));
        this->molecule[i]->setZ(pos(2));
    }

    this->moveMassCenter(0,0,0);
};

void Molecule::alignBond(int atom1, int atom2, char axis){
    // Move atom1 para a origem usando moveTail
    this->moveTail(atom1, 0, 0, 0);
    
    // Vetor da ligação
    Eigen::Vector3d bond(
        this->molecule.at(atom2)->getX() - this->molecule.at(atom1)->getX(),
        this->molecule.at(atom2)->getY() - this->molecule.at(atom1)->getY(),
        this->molecule.at(atom2)->getZ() - this->molecule.at(atom1)->getZ()
    );
    
    Eigen::Vector3d targetAxis;
    
    // Define o eixo de alinhamento
    if (axis == 'x') {
        targetAxis = Eigen::Vector3d(1.0, 0.0, 0.0);
    } else if (axis == 'y') {
        targetAxis = Eigen::Vector3d(0.0, 1.0, 0.0);
    } else if (axis == 'z') {
        targetAxis = Eigen::Vector3d(0.0, 0.0, 1.0);
    } else {
        throw std::invalid_argument("Invalid axis. Use 'x', 'y' or 'z'.");
    }
    
    // Normaliza os vetores
    Eigen::Vector3d bondNorm = bond.normalized();
    Eigen::Vector3d rotationAxis = bondNorm.cross(targetAxis);
    double angle = acos(bondNorm.dot(targetAxis));
    
    if (rotationAxis.norm() > 1e-6) { // Evita erro numérico
        rotationAxis.normalize();
        Eigen::AngleAxisd rotation(angle, rotationAxis);
        Eigen::Matrix3d rotationMatrix = rotation.toRotationMatrix();
        
        // Aplica a rotação a todos os átomos da molécula
        for (size_t i = 0; i < this->molecule.size(); ++i) {
            Eigen::Vector3d pos(this->molecule[i]->getX(), this->molecule[i]->getY(), this->molecule[i]->getZ());
            pos = rotationMatrix * pos;
            this->molecule[i]->setX(pos(0));
            this->molecule[i]->setY(pos(1));
            this->molecule[i]->setZ(pos(2));
        }

        if (this->chargePoint.size() != 0) {
            for (size_t i = 0; i < this->chargePoint.size(); ++i) {
                Eigen::Vector3d pos(this->chargePoint[i].getX(), this->chargePoint[i].getY(), this->chargePoint[i].getZ());
                pos = rotationMatrix * pos;
                this->chargePoint[i].setX(pos(0));
                this->chargePoint[i].setY(pos(1));
                this->chargePoint[i].setZ(pos(2));
            }
        }
    }
    
    this->moveTail(atom1, 0, 0, 0);
}


// Unit vector of a Cartesian axis given by its letter.
static Eigen::Vector3d axisUnitVector(char axis)
{
    if (axis == 'x') return Eigen::Vector3d(1.0, 0.0, 0.0);
    if (axis == 'y') return Eigen::Vector3d(0.0, 1.0, 0.0);
    if (axis == 'z') return Eigen::Vector3d(0.0, 0.0, 1.0);
    throw invalid_argument("Invalid axis. Use 'x', 'y' or 'z'.");
}

vector<vector<double>> Molecule::alignFrame(int atom1, int atom2, int atom3, char axis, string plane)
{
    // Checks: three different atoms inside the molecule; plane = axis + one other axis.
    int size = (int) this->molecule.size();
    for (int index : {atom1, atom2, atom3})
    {
        if (index < 0 || index >= size)
        {
            throw invalid_argument("alignFrame: atom index " + to_string(index) + " is outside the molecule (0 to " + to_string(size - 1) + ").");
        }
    }
    if (atom1 == atom2 || atom1 == atom3 || atom2 == atom3)
    {
        throw invalid_argument("alignFrame: the three atoms must be different.");
    }
    if (plane.size() != 2 || plane[0] == plane[1] || (plane[0] != axis && plane[1] != axis))
    {
        throw invalid_argument("alignFrame: plane must contain the axis and one other axis, e.g. axis='z', plane='xz'.");
    }
    char secondAxis = (plane[0] == axis) ? plane[1] : plane[0];

    // Target frame: t1 = axis, t2 = second axis of the plane, t3 completes a right-handed set.
    Eigen::Vector3d t1 = axisUnitVector(axis);
    Eigen::Vector3d t2 = axisUnitVector(secondAxis);
    Eigen::Vector3d t3 = t1.cross(t2);

    // Molecular frame: e1 along atom1->atom2, e2 = part of atom1->atom3 perpendicular to e1.
    Eigen::Vector3d r1(this->molecule[atom1]->getX(), this->molecule[atom1]->getY(), this->molecule[atom1]->getZ());
    Eigen::Vector3d r2(this->molecule[atom2]->getX(), this->molecule[atom2]->getY(), this->molecule[atom2]->getZ());
    Eigen::Vector3d r3(this->molecule[atom3]->getX(), this->molecule[atom3]->getY(), this->molecule[atom3]->getZ());

    Eigen::Vector3d bond12 = r2 - r1;
    Eigen::Vector3d bond13 = r3 - r1;
    if (bond12.norm() < 1e-8 || bond13.norm() < 1e-8)
    {
        throw invalid_argument("alignFrame: two of the atoms are at the same position.");
    }
    Eigen::Vector3d e1 = bond12.normalized();
    Eigen::Vector3d perpendicular = bond13 - bond13.dot(e1) * e1;
    if (perpendicular.norm() < 1e-6 * bond13.norm())
    {
        throw invalid_argument("alignFrame: the three atoms are collinear; the plane is not defined.");
    }
    Eigen::Vector3d e2 = perpendicular.normalized();
    Eigen::Vector3d e3 = e1.cross(e2);

    // R sends e1 -> t1, e2 -> t2, e3 -> t3:  R = T * E^T (columns of T and E are the frames).
    Eigen::Matrix3d T, E;
    T.col(0) = t1; T.col(1) = t2; T.col(2) = t3;
    E.col(0) = e1; E.col(1) = e2; E.col(2) = e3;
    Eigen::Matrix3d R = T * E.transpose();

    // new position = R * (old position - r1), for atoms and charge points.
    for (size_t i = 0; i < this->molecule.size(); ++i)
    {
        Eigen::Vector3d pos(this->molecule[i]->getX(), this->molecule[i]->getY(), this->molecule[i]->getZ());
        pos = R * (pos - r1);
        this->molecule[i]->setNewPos(pos(0), pos(1), pos(2));
    }
    for (size_t i = 0; i < this->chargePoint.size(); ++i)
    {
        Eigen::Vector3d pos(this->chargePoint[i].getX(), this->chargePoint[i].getY(), this->chargePoint[i].getZ());
        pos = R * (pos - r1);
        this->chargePoint[i].setNewPos(pos(0), pos(1), pos(2));
    }

    vector<vector<double>> rotation(3, vector<double>(3));
    for (int i = 0; i < 3; i++)
    {
        for (int j = 0; j < 3; j++)
        {
            rotation[i][j] = R(i, j);
        }
    }
    return rotation;
}

Eigen::Matrix3d Molecule::getRotationMatrix(Eigen::Vector3d pAxis, char mkAxis)
{   

    Eigen::Vector3d axis = pAxis.normalized();
    Eigen::Vector3d xAxis(3);

    // if mkAxis == x

    if (mkAxis == 'x')
    {
        xAxis << 1.0, 0.0, 0.0;
    }

    else if (mkAxis == 'y')
    {
        xAxis << 0.0, 1.0, 0.0;
    }

    else if (mkAxis == 'z')
    {
        xAxis << 0.0, 0.0, 1.0;
    }

    else
    {
        throw invalid_argument("Invalid axis. Please, use x, y or z.");
    }

    if (axis.isApprox(xAxis)){
        return Eigen::Matrix3d::Identity();
    }

    Eigen::Vector3d v = axis.cross(xAxis);

    double s = v.norm();
    double c = axis.dot(xAxis);

    Eigen::Matrix3d vx;
    vx << 0, -v(2), v(1),
          v(2), 0, -v(0),
          -v(1), v(0), 0;

    Eigen::Matrix3d rotationMatrix = Eigen::Matrix3d::Identity() + vx + vx * vx * (1 - c) / (s * s);
    return rotationMatrix;
};


void Molecule::reorderMolecule(vector <int> fixedAtoms)
{
    //create a function that reorders the molecule based on the distance with the first atom

    if (this->molecule.size() == 0)
    {
        return;   // nothing to reorder (before: molecule[0] was read from an empty list)
    }

    if (fixedAtoms.size() == 0)
    {
        vector <int> temp;
        vector <double> distances;
        vector <double> atom1 = this->molecule[0]->getPos();
        
        for (int i = 1; i < (int) this->molecule.size(); i++){
            vector <double> atom2 = this->molecule[i]->getPos();
            distances.push_back(Vector3D(atom1, atom2).magnitude());
        }
        vector <double> distancesCopy = distances;
        sort(distances.begin(), distances.end());
        for (int i = 0; i < (int) distances.size(); i++){
            for (int j = 0; j < (int) distancesCopy.size(); j++){
                if (distances[i] == distancesCopy[j]){
                    temp.push_back(j+1);
                    distancesCopy[j] = -1;
                    break;
                }
            }
        }
        AtomList tempMolecule;
        tempMolecule.push_back(this->molecule[0]);
        for (int i = 0; i < (int) temp.size(); i++){
            tempMolecule.push_back(this->molecule[temp[i]]);
        }
        this->molecule = tempMolecule;
        this->clearTopology();   // indices changed
    }
    else
    {
        // 2 or 3 fixed atoms: they come first, in the given order; the others follow,
        // sorted by distance from the first fixed atom.
        vector<pair<double, int>> distances;

        vector<double> atom1 = this->molecule[fixedAtoms[0]]->getPos();

        for (int i = 0; i < (int)this->molecule.size(); i++)
        {
            if (find(fixedAtoms.begin(), fixedAtoms.end(), i) == fixedAtoms.end())
            {
                vector<double> atom2 = this->molecule[i]->getPos();
                distances.push_back({Vector3D(atom1, atom2).magnitude(), i});
            }
        }

        sort(distances.begin(), distances.end());

        AtomList tempMolecule;
        for (int index : fixedAtoms)
        {
            tempMolecule.push_back(this->molecule[index]);
        }

        for (const auto &pair : distances)
        {
            tempMolecule.push_back(this->molecule[pair.second]);
        }

        this->molecule = tempMolecule;
        this->clearTopology();   // indices changed
    }

};

void Molecule::clearTopology(){
    this->bonds.clear();
    this->angles.clear();
    this->dihedrals.clear();
};

// Define the method doZMatrix for the Molecule class
void Molecule::doIRC(){
    this->bonds.clear();
    this->angles.clear();
    this->dihedrals.clear();
    this->getBonds();
    this->getAngles();
    this->getDihedrals();
};


vector < vector <int> > Molecule::getIRCBonds(){
    if (this->bonds.size() == 0){
        this->doIRC();
    }
    return this->bonds;
};

vector < vector <int> > Molecule::getIRCAngles(){
    if (this->angles.size() == 0){
        this->doIRC();
    }
    return this->angles;
};

vector < vector <int> > Molecule::getIRCDihedrals(){
    if (this->dihedrals.size() == 0){
        this->doIRC();
    }
    return this->dihedrals;
};

vector <Atom> Molecule::moleculeList(){
    vector <Atom> atoms;   // copies of the atoms
    for (const auto& atom : this->molecule){
        atoms.push_back(*atom);
    };
    return atoms;
};

Molecule::iterator Molecule::begin(){
    return this->molecule.begin();
};

Molecule::iterator Molecule::end(){
    return this->molecule.end();
};

void Molecule::removeAtom(int atomNumber){
    if (atomNumber < 0 || atomNumber >= (int) this->molecule.size()){
        throw out_of_range("removeAtom: atom " + to_string(atomNumber) + " is outside the molecule (" + to_string(this->molecule.size()) + " atoms).");
    };
    this->molecule.erase(this->molecule.begin() + atomNumber);
    this->clearTopology();
};

void Molecule::clear()
{
    this->molecule.clear();
    this->clearTopology();
};

void Molecule::removeAtom(Atom atom){
    for (int i = 0; i < (int) this->molecule.size(); i++){
        if (atom == *this->molecule[i]){
            this->molecule.erase(this->molecule.begin() + i);
            this->clearTopology();
            break;
        };
    };
};

string Molecule::toStr(){
    vector <pair <string, int> > s;
    string result = "Molecule ";
    if (this->molecule.size() == 0){
        result += "with no atoms";   // before: molecule[0] was read from an empty list
    } else {
        s.push_back(pair <string, int> {this->molecule[0]->getAtomicSymbol(), 1});
    };
    for (int i = 1; i < (int) this->molecule.size(); i++){
        string symbol = this->molecule[i]->getAtomicSymbol();
        for (int j = 0; j < (int) s.size(); j++){
            if (symbol == s[j].first){
                int value = s[j].second + 1;
                s.at(j) = (pair<string, int> {symbol, value});
                break;
            } else if (j == (int) s.size()-1) {
                s.push_back(pair <string, int> {symbol, 1});
                break;
            } else {
                continue;
            };
        };
    };
    for (int i = 0; i < (int) s.size(); i++){
        result = result + s[i].first + "_{"  + to_string(s[i].second) + "}";
    };
    result = result + ", with charge " + to_string(this->charge);
    if (this->multiplicity != 0){
        result = result + " and multiplicity " + to_string(this->multiplicity) ;
    };
    if (this->chargePoint.size() != 0){
        result = result + " and with " + to_string(this->chargePoint.size()) + " charge points";
    };
    return result;
};

bool Molecule::operator==(Molecule mol){
    if ((int) this->molecule.size() ==(int) mol.getSize()){
        for (int i = 0; i < (int) this->molecule.size(); i++){
            if (*this->molecule[i] == mol.getAtomObj(i)){
                continue;
            } else {
                return 0;
            };
        };
    } else{
        return 0;
    };
    return 1;
};

bool Molecule::operator!=(Molecule mol){
    if ((int) this->molecule.size() == (int) mol.getSize()){
        for (int i = 0; i < (int) this->molecule.size(); i++){
            if (*this->molecule[i] == mol.getAtomObj(i)){
                continue;
            } else {
                return 1;
            };
        };
    } else{
        return 1;
    };
    return 0;
};

bool Molecule::operator<(Molecule mol){
    if ((int) this->molecule.size() < (int) mol.getSize()){
        return 1;
    } else {
        return 0;
    };
};

bool Molecule::operator>(Molecule mol){
    if ((int) this->molecule.size() > (int) mol.getSize()){
        return 1;
    } else {
        return 0;
    };
};

void Molecule::removeElement(string element){
    // Keep the atoms of other elements (the same shared atoms, so Python handles to them stay attached).
    // Atoms store normalised symbols ("Cl"), so compare with the normalised spelling of `element`.
    string symbol = PeriodicTable::shared().canonicalSymbol(element);
    AtomList kept;
    for (const auto& atom : this->molecule){
        if (atom->getAtomicSymbol() != symbol){
            kept.push_back(atom);
        };
    };
    this->molecule = kept;
    this->clearTopology();
};

Molecule Molecule::copy(){
    Molecule temp = Molecule();
    for (int i = 0; i < (int) this->molecule.size(); i++){
        temp.addAtom(*this->molecule[i]);   // copy of each atom
    };
    for (int i = 0; i < (int) this->chargePoint.size(); i++){
        temp.addChargePoints(this->chargePoint[i]);
    };
    return temp;
};

double Molecule::getMolecularMass(){
    double molMass = 0;
    for (int i = 0; i < (int) this->molecule.size(); i++) {
        molMass = molMass + this->molecule[i]->getAtomicMass();
    }
    return molMass;
};
