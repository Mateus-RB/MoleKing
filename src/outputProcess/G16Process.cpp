//   CPP FILE HEADER //
//
//   File:        [G16Process.cpp]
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

#include "G16Process.hpp"
#include <functional>
#include <algorithm>
#include <string_view>
#include <limits>

//!----------------------- G16LOGfile -----------------------//

G16LOGfile::G16LOGfile(string filePath, bool polarAsw, bool tdAsw, bool thermoAsw, bool cpAsw, int link)
    : ntFound(false), stdFound(false), scfConvergence(true), str_filePath(filePath), polarAsw(polarAsw), tdAsw(tdAsw), thermoAsw(thermoAsw), cpAsw(cpAsw), link(link)
{
    // SET FUNCTIONS

    detectLink();

    if (this->linkRanges.size() == 1)
    {
       this->selectedLink = 0;
    }

    else if (this->linkRanges.size() > 1)
    {
        if (link > int(this->linkRanges.size()))
        {   
            throw runtime_error("ERROR in G16LOGfile::G16LOGfile(): Invalid log number. The number of link calculation(s) found in the log file is " + to_string(this->linkRanges.size()) + ".");
        }

        else if (link == 0)
        {
            //Throw an error if the user try to use link = 0. Tell him to use link = -1 to get the last link, or 1,2,3..
            throw runtime_error("ERROR in G16LOGfile::G16LOGfile(): Invalid log number. If you want to use the last link calculation, please use link = -1. To use the first link calculation, please use link = 1.");
        }

        else if (link == -1)
        {
            this->selectedLink = this->linkRanges.size() - 1;
        }

        else if (link < 0 && link != -1)
        {
            throw runtime_error("ERROR in G16LOGfile::G16LOGfile(): Invalid log number. Log number can't be a negative number, except -1.");
        }

        else
        {
            this->selectedLink = link - 1;
        };
    };

    // sorting this->existentsMethods by length to avoid partial matches

    sort(this->existentsMethods.begin(), this->existentsMethods.end(),
         [](const string &a, const string &b) {
             return a.length() > b.length();
    });

    readLOGFile();
    setEnergies();
    setMolecule();
    setDipole();
    setHOMO();
    setLUMO();
    setOrbitals();

    if (tdAsw)
    {   
        setTransitions();
    }

    if (polarAsw)
    {
        this->vecNLOFrec = {0.000};
        setNLO();
        setNLOFrequency();
        setAlpha();
        setBeta();
        setGamma();
    };

    if (thermoAsw)
    {
        setVibFrequencies();
        setIsLinear();
        setPrincipalAxesInertia();
        set_thetha_r();
        //set_qVib();
        //set_qRot();
        // set_qTrans();
        // set_qTot();
    };
};

//!----------------------- Set Functions -----------------------//


// ===============================================================================================
// B-39: targeted reader. The whole log is read once into fileText; each link is a [start, end) range in
// it. Every quantity is found with one search over the selected link instead of a loop over all lines:
//   forward, first occurrence : route/method, charge/multiplicity, basis, convergence warning, point charges
//   backward, last occurrence : SCF energy, geometry, dipole, orbitals, date, thermochemistry lines
//   backward to a block, then every line in it : excited states (tdAsw), NLO tables (polarAsw)
//   all occurrences (forward)  : vibrational frequencies (thermoAsw)
// The sub-parsers (setHOMO, setNLO, setTransitions, ...) receive the same text as before.
// ===============================================================================================

// Last occurrence of `marker` in `text`, searching from the end (Boyer-Moore-Horspool on the reversed text;
// std::string::rfind compares at every position and is much slower).
static size_t findLast(string_view text, string_view marker)
{
    if (marker.empty() || marker.size() > text.size())
    {
        return string_view::npos;
    };
    boyer_moore_horspool_searcher<string_view::const_reverse_iterator> searcher(marker.rbegin(), marker.rend());
    auto it = search(text.rbegin(), text.rend(), searcher);
    if (it == text.rend())
    {
        return string_view::npos;
    };
    return static_cast<size_t>(it.base() - text.begin()) - marker.size();
}

static size_t lineBegin(string_view text, size_t pos)
{
    size_t nl = (pos == 0) ? string_view::npos : text.rfind('\n', pos - 1);
    return (nl == string_view::npos) ? 0 : nl + 1;
}

static size_t lineEnd(string_view text, size_t pos)
{
    size_t nl = text.find('\n', pos);
    return (nl == string_view::npos) ? text.size() : nl;
}

static string lineAt(string_view text, size_t pos)
{
    size_t b = lineBegin(text, pos);
    return string(text.substr(b, lineEnd(text, pos) - b));
}

// Position of the line after the one containing pos (text.size() at the end).
static size_t nextLine(string_view text, size_t pos)
{
    size_t e = lineEnd(text, pos);
    return (e < text.size()) ? e + 1 : text.size();
}

// Lines from `from` (a line start) up to, not including, the first line containing any of `stops`;
// each line followed by "\n" (as the old getline loops built them).
static string linesUntil(string_view text, size_t from, const vector<string>& stops)
{
    string out;
    size_t p = from;
    while (p < text.size())
    {
        size_t e = lineEnd(text, p);
        string_view line = text.substr(p, e - p);
        for (const string& stop : stops)
        {
            if (line.find(stop) != string_view::npos)
            {
                return out;
            };
        };
        out.append(line.data(), line.size());
        out += "\n";
        p = (e < text.size()) ? e + 1 : text.size();
    };
    return out;
}

// Geometry block text -> the atom lines only (same trimming as before).
static string trimOrientationBlock(string block)
{
    for (int i = 0; i < 4; i++)
    {
        block = block.substr(block.find("\n") + 1);
    };
    block = block.substr(0, block.rfind("---------------------------------------------------------------------\n"));
    block = block.substr(0, block.rfind(" ---------------------------------------------------------------------"));
    block = block.substr(0, block.rfind("\n"));
    return block;
}

string_view G16LOGfile::linkText() const
{
    const pair<size_t, size_t>& r = this->linkRanges[this->selectedLink];
    return string_view(this->fileText).substr(r.first, r.second - r.first);
}

// Function to detect if the log have a link calculation
void G16LOGfile::detectLink()
{
    ifstream log_file(this->str_filePath, ios::binary);
    if (!log_file.is_open())
    {
        throw runtime_error("ERROR in G16LOGfile::readLOGFile(): File not found. Please check your file path.");
    };
    // Read the whole file at once (size known in advance: one allocation, one copy of the text).
    log_file.seekg(0, ios::end);
    this->fileText.resize(static_cast<size_t>(log_file.tellg()));
    log_file.seekg(0, ios::beg);
    log_file.read(&this->fileText[0], static_cast<streamsize>(this->fileText.size()));
    log_file.close();

    // A link ends with the line containing " Normal termination"; the next one starts on the following line.
    string_view text(this->fileText);
    size_t start = 0;
    for (size_t p = text.find(" Normal termination"); p != string_view::npos; p = text.find(" Normal termination", start))
    {
        size_t end = nextLine(text, p);
        this->linkRanges.emplace_back(start, end);
        this->ntFound = true;
        start = end;
    };
    if (start < text.size())
    {
        this->linkRanges.emplace_back(start, text.size());
    };

    // Every Gaussian job step starts by running l1.exe: " Initial command:" + " Entering Link 1 = .../l1.exe"
    // for a new job or --Link1-- step, " (Enter .../l1.exe)" + " Link1:  Proceeding to internal job step"
    // for compound jobs such as Opt Freq. Text after the last "Normal termination" with none of these
    // is not a step (e.g. a cluster job script appending "real/user/sys" timings): drop it instead of
    // treating it as an extra link.
    if (this->linkRanges.size() > 1)
    {
        string_view tail = text.substr(this->linkRanges.back().first);
        if (tail.find(" Initial command:") == string_view::npos
            && tail.find("l1.exe") == string_view::npos
            && tail.find(" Link1:") == string_view::npos)
        {
            this->linkRanges.pop_back();
        };
    };

    // If ntFound is false, throw an error
    if (!ntFound)
    {
        throw runtime_error("Normal termination of Gaussian not found in the log. Please check your log file.");
    };
}

// Function to read file and extract the information (targeted searches, see the B-39 note above)
void G16LOGfile::readLOGFile()
{
    string_view text = this->linkText();
    const size_t npos = string_view::npos;

    // --- forward, first occurrence ------------------------------------------------------------
    // Method: first route line (" #") whose text contains a known method name (case-insensitive).
    for (size_t p = text.find(" #"); p != npos && this->method.empty(); p = text.find(" #", p + 1))
    {
        string lowerLine = lineAt(text, p);
        transform(lowerLine.begin(), lowerLine.end(), lowerLine.begin(), [](unsigned char c){ return std::tolower(c); });
        for (const auto& methodName : this->existentsMethods)
        {
            string lowerMethod = methodName;
            transform(lowerMethod.begin(), lowerMethod.end(), lowerMethod.begin(), [](unsigned char c){ return std::tolower(c); });
            if (lowerLine.find(lowerMethod) != string::npos)
            {
                this->method = methodName;
                break;
            };
        };
    };

    // Charge and multiplicity: first line starting with " Charge =" (whole system in counterpoise jobs).
    size_t pc = (text.compare(0, 9, " Charge =") == 0) ? 0 : text.find("\n Charge =");
    if (pc != npos)
    {
        istringstream words(lineAt(text, (pc == 0) ? 0 : pc + 1));
        string w0, w1, w3, w4;   // "Charge" "=" ... "Multiplicity" "="
        words >> w0 >> w1 >> this->charge >> w3 >> w4 >> this->multiplicity;
        this->chargeFound = true;
    };

    // Basis: first "Standard basis:" (identical in every occurrence of a link).
    size_t pb = text.find("Standard basis:");
    if (pb != npos)
    {
        this->basisValue = string(text.substr(pb + 16, lineEnd(text, pb) - pb - 16));
    };

    // SCF convergence warning anywhere in the link.
    if (text.find("Convergence criterion not met") != npos)
    {
        this->scfConvergence = false;
    };

    // Point charges (cpAsw): lines after the first "Point Charges:" up to " Pt Chg Charge= ".
    if (this->cpAsw)
    {
        size_t pp = text.find("Point Charges:");
        if (pp != npos)
        {
            this->cpSTR = linesUntil(text, nextLine(text, pp), {" Pt Chg Charge= "});
        };
    };

    // --- backward, last occurrence ------------------------------------------------------------
    // SCF energy (correlated totals: setEnergies).
    size_t ps = findLast(text, "SCF Done:");
    if (ps != npos)
    {
        string value = lineAt(text, ps);
        value = value.substr(value.find("SCF Done:"));
        size_t eq = value.find("="), au = value.find("A.U.");
        this->scfValue = stod(value.substr(eq + 2, au - eq - 3));
        this->scfFound = true;
    };

    // Date: last "Normal termination of Gaussian" line (the year, without the final '.').
    size_t pn = findLast(text, " Normal termination of Gaussian");
    if (pn != npos)
    {
        string ntLine = lineAt(text, pn);
        this->info = ntLine.substr(ntLine.size() - 5);
        this->info.pop_back();
    };

    // Dipole: last " Tot=" line that is not a "Dipole=" / "NTot=" line.
    for (size_t pd = findLast(text, " Tot="); pd != npos; pd = findLast(text.substr(0, lineBegin(text, pd)), " Tot="))
    {
        string dipoleLine = lineAt(text, pd);
        if (dipoleLine.find("Dipole=") == string::npos && dipoleLine.find("NTot=") == string::npos)
        {
            this->dipoleStorage.emplace_back(dipoleLine);
            break;
        };
    };

    // Geometry: last Standard orientation block, otherwise last Input orientation block.
    size_t pstd = findLast(text, "Standard orientation:");
    if (pstd != npos)
    {
        this->stdFound = true;
        this->moleculeSTR = trimOrientationBlock(linesUntil(text, nextLine(text, pstd),
            {"Distance matrix (angstroms):", " Rotational constants (GHZ): ", " Standard basis:"}));
    }
    else
    {
        size_t pin = findLast(text, "Input orientation:");
        if (pin == npos)
        {
            throw runtime_error("ERROR in G16LOGfile: no molecular geometry (Input or Standard orientation) found in link " + to_string(this->link) + " of " + this->str_filePath + ".");
        };
        this->moleculeSTR = trimOrientationBlock(linesUntil(text, nextLine(text, pin),
            {"Distance matrix (angstroms):", " Rotational constants (GHZ): ", "Stoichiometry", " Standard basis:"}));
    };

    // Orbital energies: the last population block. Alpha occupied lines up to the first alpha virtual line,
    // alpha virtual lines up to the end markers, then (open shell) the beta occupied and virtual lines.
    size_t pa = findLast(text, " Alpha  occ. eigenvalues --");
    if (pa != npos)
    {
        size_t first = lineBegin(text, pa);   // walk back to the first alpha occupied line of the block
        while (first > 0)
        {
            size_t prev = lineBegin(text, first - 1);
            if (text.substr(prev, first - prev).find(" Alpha  occ. eigenvalues --") == npos)
            {
                break;
            };
            first = prev;
        };
        const vector<string> blockEnd = {"          Condensed to atoms (all electrons):", "     Molecular Orbital Coefficients:", " Electronic spatial extent (au):"};
        this->aHomoStorage.emplace_back(linesUntil(text, first, {" Alpha virt. eigenvalues --"}));
        size_t pav = text.find(" Alpha virt. eigenvalues --", first);
        if (pav != npos)
        {
            vector<string> alphaEnd = blockEnd;
            alphaEnd.push_back("  Beta  occ. eigenvalues --");
            this->aLumoStorage.emplace_back(linesUntil(text, lineBegin(text, pav), alphaEnd));
            // beta block (open shell) starts right where the alpha virtual lines end
            size_t pbo = lineBegin(text, pav) + this->aLumoStorage.back().size();
            if (pbo < text.size() && text.substr(pbo, lineEnd(text, pbo) - pbo).find(" Beta  occ. eigenvalues --") != npos)
            {
                this->bHomoStorage.emplace_back(linesUntil(text, pbo, {" Beta virt. eigenvalues --"}));
                size_t pbv = pbo + this->bHomoStorage.back().size();
                if (pbv < text.size())
                {
                    this->bLumoStorage.emplace_back(linesUntil(text, pbv, blockEnd));
                };
            };
        };
    };

    // --- thermochemistry (thermoAsw) ------------------------------------------------------------
    if (this->thermoAsw)
    {
        // all vibrational frequency lines, in order
        for (size_t pf = text.find(" Frequencies --"); pf != npos; pf = text.find(" Frequencies --", nextLine(text, pf)))
        {
            this->vibFrequenciesStorage.emplace_back(lineAt(text, pf) + "\n");
        };
        // principal axes: the eigenvalue line two lines after the first header
        size_t pax = text.find(" Principal axes and moments of inertia in atomic units:");
        if (pax != npos)
        {
            size_t l2 = nextLine(text, nextLine(text, pax));
            this->principalAxisSTR = lineAt(text, l2) + "\n";
        };
        auto lastNumberAfterEquals = [&](const char* marker, double& target) {
            size_t p = findLast(text, marker);
            if (p == npos) return false;
            string l = lineAt(text, p);
            string v = l.substr(l.find("=") + 1);
            v.erase(0, v.find_first_not_of(" \t"));
            v.erase(v.find_last_not_of(" \t\r\n") + 1);
            target = stod(v);
            return true;
        };
        lastNumberAfterEquals("Sum of electronic and zero-point Energies=", this->ZPE);
        lastNumberAfterEquals("Sum of electronic and thermal Enthalpies=", this->H);
        if (lastNumberAfterEquals("Sum of electronic and thermal Free Energies=", this->G))
        {
            this->thermoFound = true;   // bug 6: thermochemistry block present in this link
        };
        size_t pz = findLast(text, " Zero-point vibrational energy");
        if (pz != npos)
        {
            string l = lineAt(text, nextLine(text, pz));   // "      65.02685 (Kcal/Mol)"
            string v = l.substr(0, l.find(")") + 1);
            v.erase(0, v.find_first_not_of(" \t"));
            v.erase(v.find_last_not_of(" \t\r\n") + 1);
            this->ZPVE = stod(v);
        };
        size_t psig = findLast(text, "Rotational symmetry number");
        if (psig != npos)
        {
            string l = lineAt(text, psig);
            string v = l.substr(l.find_last_of(" ") + 1);
            v.erase(v.find_last_not_of(".\t\r\n") + 1);
            this->sigma_r = stod(v);
        };
        size_t pS = findLast(text, "                     E (Thermal)             CV                S");
        if (pS != npos)
        {
            istringstream iss(lineAt(text, nextLine(text, nextLine(text, pS))));
            vector<string> results((istream_iterator<string>(iss)), istream_iterator<string>());
            this->S = stod(results[results.size() - 1]);
        };
        size_t pq = findLast(text, " Electronic      0");
        if (pq != npos)
        {
            string l = lineAt(text, pq);
            size_t dPos = l.find("D");
            if (dPos != string::npos)
            {
                l.replace(dPos, 1, "e");
            };
            istringstream iss(l);
            vector<string> results((istream_iterator<string>(iss)), istream_iterator<string>());
            this->qEle = stod(results[1]);
        };
    };

    // --- blocks: excited states (tdAsw) and NLO tables (polarAsw) ---------------------------------
    if (this->tdAsw)
    {
        // all "Excited State" lines of the last excitation block (one block per optimisation step)
        size_t pt = findLast(text, "Excitation energies and oscillator strengths:");
        for (size_t p = text.find("Excited State ", (pt == npos) ? 0 : pt); p != npos; p = text.find("Excited State ", nextLine(text, p)))
        {
            string l = lineAt(text, p);
            if (l.find("Excited State =") == string::npos && l.find("symmetry could not be determined.") == string::npos)
            {
                this->tdStorage.emplace_back(l);
            };
        };
    };
    if (this->polarAsw)
    {
        const vector<string> dashes = {" ----------------------------------------------------------------------"};
        size_t pi = findLast(text, "Electric dipole moment (input orientation):");
        if (pi != npos)
        {
            this->polarStorageInp.emplace_back(lineAt(text, pi) + "\n" + linesUntil(text, nextLine(text, pi), dashes));
        };
        size_t pdo = findLast(text, " Electric dipole moment (dipole orientation):");
        if (pdo != npos)
        {
            this->dipFinder = true;
            this->polarStorageDip.emplace_back(lineAt(text, pdo) + "\n" + linesUntil(text, nextLine(text, pdo), dashes));
        };
    };
};

// Function to set the molecule object using the extracted geometry
void G16LOGfile::setMolecule()
{   
    stringstream ss(this->moleculeSTR);
    string line;
    int i = 0;
    while (getline(ss, line))
    {   
        istringstream iss(line);
        vector<string> results((istream_iterator<string>(iss)), istream_iterator<string>());
        this->mol.addAtom(stoi(results[1]), stod(results[3]), stod(results[4]), stod(results[5]));  
        i++;
    };
    this->mol.setCharge(this->charge);
    this->mol.setMultiplicity(this->multiplicity);
    // If the molecule object has no atoms, throw an error
    if (this->mol.getSize() == 0)
    {
        throw runtime_error("Molecule not found in the log. Please check your output file.");
    };
    // if cpAsw is true get the chargePoints from LOG
    if (this->cpAsw)
    {
        setChargePoints();
    };
};

void G16LOGfile::setChargePoints()
{   
    stringstream ss(this->cpSTR);
    string line;
    int i = 0;
    while (getline(ss, line))
    {   
        istringstream iss(line);
        vector<string> results((istream_iterator<string>(iss)), istream_iterator<string>());
        this->mol.addChargePoints(stod(results[1]), stod(results[2]), stod(results[3]), stod(results[5]));
        i++;
    };
};

void G16LOGfile::setOrbitals()
{   
    if (this->bOccupied.size() > 0 && this->bUnoccupied.size() > 0) {
        this->bOrbitals["Beta_Unoccupied"] = this->bUnoccupied;
        this->bOrbitals["Beta_Occupied"] = this->bOccupied;
        this->bOrbitals["Alpha_Unoccupied"] = this->Unoccupied;
        this->bOrbitals["Alpha_Occupied"] = this->Occupied;
    }
    else
    {
        this->Orbitals["Unoccupied"] = this->Unoccupied;
        this->Orbitals["Occupied"] = this->Occupied;
    }
};

// Function to set the HOMO orbital of the calculation
void G16LOGfile::setHOMO()
{
    vector<string> temp;
    string aHomoAuxiliary;
    if (this->aHomoStorage.empty()) return;   // no orbital energies in this link (Pop=None, incomplete job)
    aHomoAuxiliary = this->aHomoStorage[this->aHomoStorage.size() - 1];
    stringstream ss(aHomoAuxiliary);

    while (getline(ss, line))
    {   
        istringstream iss(line);
        vector<string> results ((istream_iterator<string>(iss)), istream_iterator<string>());

        for (int i = 4; i < results.size(); i++)
        {   
            try
            {   
                temp.emplace_back(results[i]);
            }
            catch (const std::exception &e)
            {
                // If the string cannot be converted to a double, ignore it
            };
        }
    };
    
    if (this->bHomoStorage.size() > 0)
    {
        vector<string> bTemp;
        string bHomoAuxiliary;
        bHomoAuxiliary = this->bHomoStorage[this->bHomoStorage.size()-1];
        stringstream ss(bHomoAuxiliary);

        while (getline(ss, line))
        {   
            istringstream iss(line);
            vector<string> bResults ((istream_iterator<string>(iss)), istream_iterator<string>());

            for (int i = 4; i < bResults.size(); i++)
            {   
                try
                {   
                    bTemp.emplace_back(bResults[i]);
                }
                catch (const std::exception &e)
                {
                    // If the string cannot be converted to a double, ignore it
                };
            }
        };  
        this->bOccupied = bTemp;
    }
    this->Occupied = temp;
};

// Function to set the LUMO orbital of the calculation
void G16LOGfile::setLUMO()
{   
    vector<string> temp;
    string aLumoAuxiliary;
    if (this->aLumoStorage.empty()) return;   // no orbital energies in this link (Pop=None, incomplete job)
    aLumoAuxiliary = this->aLumoStorage[this->aLumoStorage.size() - 1];
    stringstream ss(aLumoAuxiliary);

    while (getline(ss, line))
    {   
        istringstream iss(line);
        vector<string> results ((istream_iterator<string>(iss)), istream_iterator<string>());

        for (int i = 4; i < results.size(); i++)
        {   
            try
            {   

                temp.emplace_back(results[i]);
            }
            catch (const std::exception &e)
            {
                // If the string cannot be converted to a double, ignore it
            };
        }
    }

    if (this->bLumoStorage.size() > 0)
    {
        vector<string> bTemp;
        string bLumoAuxiliary;
        bLumoAuxiliary = this->bLumoStorage[this->bLumoStorage.size()-1];
        stringstream ss(bLumoAuxiliary);

        while (getline(ss, line))
        {   
            istringstream iss(line);
            vector<string> bResults ((istream_iterator<string>(iss)), istream_iterator<string>());

            for (int i = 4; i < bResults.size(); i++)
            {   
                try
                {   
                    bTemp.emplace_back(bResults[i]);
                }
                catch (const std::exception &e)
                {
                    // If the string cannot be converted to a double, ignore it
                };
            }
        };  
        this->bUnoccupied = bTemp;
    }

    this->Unoccupied = temp;
};

// Function to set the transitions of the calculation
void G16LOGfile::setTransitions()
{   
    //if tdAsw is false, throw an error
    if (!this->tdAsw)
    {
        throw runtime_error("Please, add tdAsw=1 to the G16LOGfile object to get the transitions.");
    }
    // if true, iterate through the tdStorage vector
    for (int i = 0; i < this->tdStorage.size(); i++)
    {
        stringstream ss(this->tdStorage[i]);
        string line;
        while (getline(ss, line))
        {   
            // if the line contains "Excited State", extract the information
            if (line.find("Excited State") != string::npos)
            {
                istringstream iss(line);
                vector<string> results((istream_iterator<string>(iss)), istream_iterator<string>());
                // extract the state, energy, wavelength and oscillator strength, and conver it to the correct type
                string state = results[2];
                state.pop_back();
                int stateInt = stoi(state);
                string energy = results[4];
                double transitionEnergyDouble = stod(energy);
                string wv = results[6];
                double wvDouble = stod(wv);
                string osc = results[8];

                //this is removing the first two characters of the string, which are the F=
                osc.erase(0, 2);
                double oscDouble = stod(osc);

                // create a map with the extracted information and add it to the transitions map
                map<string, double> values = {
                    {"Energy", transitionEnergyDouble},
                    {"Wavelength", wvDouble},
                    {"Oscillation_Strength", oscDouble}};
                this->transitions[stateInt] = values;
            };
        };
    };
};

// Function to set the dipole moment of the calculation
void G16LOGfile::setDipole()
{   
    if (this->dipoleStorage.size() > 0)
    {
        stringstream ss(this->dipoleStorage.back());
        string line;
        while (getline(ss, line))
        {
            istringstream iss(line);
            vector<string> results((istream_iterator<string>(iss)), istream_iterator<string>());
            this->dipoleX = stod(results[1]);
            this->dipoleY = stod(results[3]);
            this->dipoleZ = stod(results[5]);
            this->dipoleTot = stod(results[7]);
        };
    };
};

//!----------------------- Get Functions -----------------------//

// Function to user get the date and time of the calculation
string G16LOGfile::getDate()
{
    return this->info;
};

// Function to user get the SCF energy 

// Bug 2: total energies of correlated and double-hybrid methods. Each pattern is searched once, backwards
// over the selected link (lastIndexOf), so its last occurrence is found without adding work to the line loop.
// The printed lines are used, not the archive block (archive entries have no space after '=').
// Returns NaN when the pattern is not in the link.
static double lastValueAfter(string_view text, string_view marker){
    size_t pos = findLast(text, marker);   // fast backward search (B-39)
    if (pos == string_view::npos){
        return numeric_limits<double>::quiet_NaN();
    };
    size_t start = pos + marker.size();
    size_t end = text.find('\n', start);
    string value(text.substr(start, end - start));
    replace(value.begin(), value.end(), 'D', 'E');   // Fortran exponent: -0.75D+02
    return stod(value);
}

void G16LOGfile::setEnergies()
{
    string_view text = this->linkText();
    this->eCCSDT  = lastValueAfter(text, "\n CCSD(T)= ");        // CCSD(T)= -0.75012310140D+02
    this->eQCISDT = lastValueAfter(text, "\n QCISD(T)= ");
    this->eCorr   = lastValueAfter(text, "E(Corr)=");             // converged CCSD / QCISD / CISD total
    this->eMP4    = lastValueAfter(text, "UMP4(SDTQ)=");
    this->eMP3    = lastValueAfter(text, "EUMP3=");
    this->eMP2    = lastValueAfter(text, "EUMP2 =");
    // double hybrid: " E2(B2PLYP) = -0.12D-01 E(B2PLYP) = -0.752D+02" (same line, any functional name)
    this->eDoubleHybrid = numeric_limits<double>::quiet_NaN();
    size_t e2 = findLast(text, " E2(");
    if (e2 != string::npos){
        size_t lineEnd = text.find('\n', e2);
        size_t total = text.find(" E(", e2);
        if (total != string::npos && total < lineEnd){
            size_t eq = text.find('=', total);
            string value(text.substr(eq + 1, lineEnd - eq - 1));
            replace(value.begin(), value.end(), 'D', 'E');
            this->eDoubleHybrid = stod(value);
        };
    };
};

double G16LOGfile::getEnergy()
{   
    // Highest level present in the link (bug 2): CCSD(T)/QCISD(T) > E(Corr) (CCSD, QCISD, CISD)
    // > MP4(SDTQ) > MP3 > MP2 > double hybrid > SCF (HF / DFT).
    for (double e : {this->eCCSDT, this->eQCISDT, this->eCorr, this->eMP4, this->eMP3, this->eMP2, this->eDoubleHybrid})
    {
        if (!std::isnan(e))
        {
            return e;
        };
    };
    if (!this->scfFound)
    {
        throw runtime_error("ERROR in G16LOGfile::getEnergy(): no energy found in this link of " + this->str_filePath + ".");
    };
    // If scfConvergence is true, return the scfValue
    if (this->scfConvergence)
    {
        return this->scfValue;
    }
    // If scfConvergence is false, print a message to the console, to warn the user
    else
    {
        cerr << "WARNING in G16LOGfile::getEnergy(" << this->str_filePath << "): SCF convergence not achieved. Please check your log file for 'Convergence criterion not met.'" << endl;
        return this->scfValue;
    };
};

// Function to user get the basis set used
string G16LOGfile::getBasis()
{
    return this->basisValue;
};

// Function to user get the method used
string G16LOGfile::getMethod()
{
    return this->method;
};

// Function to user get the molecule object
Molecule G16LOGfile::getMolecule()
{
    // If stdFound is true, print a message to the console
    if (!this->stdFound)
    {
        // check if this->filePath have / or not. if have, then split the string and get the last string, else just get the string
        string temp = this->str_filePath;
        if (temp.find("/") != string::npos)
        {
            temp = temp.substr(temp.find_last_of("/") + 1);
        };
    };
    return this->mol;
};

// Function to user get the orbitals
map<string, vector<string>> G16LOGfile::getOrbitals() 
{
    if (this->Occupied.empty())
    {
        throw runtime_error("ERROR in G16LOGfile::getOrbitals(): no orbital energies in this link (job without population output, or incomplete job).");
    }   
    if (this->bOccupied.size() > 0 && this->bUnoccupied.size() > 0)
    {   
        //throw an warning
        return this->bOrbitals;
    }
    else
    {
        return this->Orbitals;

    }
};

// Function to user get the HOMO value;
vector<double> G16LOGfile::getHOMO(int index) 
{
    if (this->Occupied.empty())
    {
        throw runtime_error("ERROR in G16LOGfile::getHOMO(): no orbital energies in this link (job without population output, or incomplete job).");
    }   
    if (index > 0)
    {
        // If the index is positive, throw an exception
        throw out_of_range("ERROR in G16LOGfile::getHOMO(): Invalid index. Index can't be a positive number. If you're looking for LUMO orbitals try to use: getLUMO(+n) function.");
    }

    else if (abs(index) == this->Occupied.size() || abs(index) > this->Occupied.size())
    {
        // If the index is greater than the number of HOMO orbitals found in the log file, throw an exception.
        throw out_of_range("ERROR in G16LOGfile::getHOMO(): Index out of range. Index greather than the number greater than the number of HOMO orbitals found in the log file. Number of orbital found: " + to_string(this->Occupied.size()) + ".");
    }

    else if (index == 0)
    {
        // If the index is 0, return the last value in the temp vector
        if (this->bOccupied.size() > 0)
        {
            this->bHomoValue = stod(this->bOccupied[this->bOccupied.size() - 1]);
        }
        this->aHomoValue = stod(this->Occupied[this->Occupied.size() - 1]);
    }

    else
    {
        // subtract 1 from the index, the default one is zero then the index will be -1 [Highest occ molecular orbital], so if the user puts the -1, in C++ we'll look for the index -2 that will be the HOMO-1 orbital. Then return the value at that index in the temp vector
        index += -1;

        if (this->bOccupied.size() > 0)
        {
            this->bHomoValue = stod(this->bOccupied[this->bOccupied.size() + index]);
        }
        
        this->aHomoValue = stod(this->Occupied[this->Occupied.size() + index]);
    };

    if (this->bOccupied.size() > 0)
    {   
        cerr << "WARNING in G16LOGfile::getHOMO(). Your job is an Open Shell. Please, use as alpha_HOMO, beta_HOMO = getHOMO()." << endl;
        return {this->aHomoValue, this->bHomoValue};
    } 

    else 
    {
        return {this->aHomoValue};
    }
};

// Function to user get the LUMO value;
vector<double> G16LOGfile::getLUMO(int index)
{
    if (this->Unoccupied.empty())
    {
        throw runtime_error("ERROR in G16LOGfile::getLUMO(): no orbital energies in this link (job without population output, or incomplete job).");
    }
    if (index < 0)
    {
        // If the index is negative, throw an exception
        throw out_of_range("ERROR in G16LOGfile::getLUMO(): Invalid index. Index can't be a negative number. If you're looking for HOMO orbitals try to use: getHOMO(-n) function.");
    }

    else if (index > this->Unoccupied.size() - 1)
    {
        // If the index is greater than the number of LUMO orbitals found in the log file, throw an exception
        throw out_of_range("ERROR in G16LOGfile::getLUMO(): Index out of range.  Index greater than the number of HOMO orbitals found in the log file. Number of orbital found: " + to_string(this->Unoccupied.size()) + ".");
    }

    else
    {
        // If the index is valid, return the value at that index in the temp vector
        if (this->bUnoccupied.size() > 0)
        {
            this->bLumoValue = stod(this->bUnoccupied[index]);
        }
        this->aLumoValue = stod(this->Unoccupied[index]);
    };

    if (this->bUnoccupied.size() > 0)
    {   
        cerr << "WARNING in G16LOGfile::getLUMO(). Your job is an Open Shell. Please, use as alpha_LUMO, beta_LUMO = getLUMO()." << endl;
        return {this->aLumoValue, this->bLumoValue};
    } 

    else 
    {
        return {this->aLumoValue};
    }
};

// get Transitions
map<int, map<string, double>> G16LOGfile::getTransitions(int index)
{
    if (index < 0)
    {
        throw runtime_error("ERROR in G16LOGfile::getTransitions(): Invalid index. Excited state indices start at 1.");
    }
    else if (index > this->transitions.size())
    {
        throw runtime_error("ERROR in G16LOGfile::getTransitions(): Invalid index. The number of excited states found in the log file is " + to_string(this->transitions.size()) + ".");
    }

    else if (index == 0)
    {
        if (this->tdAsw && this->transitions.size() == 0)
        {
            throw runtime_error("ERROR in G16LOGfile::getTransitions(): No transitions found in the log file.");
        };

        return this->transitions;
    }
    else
    {
        map<int, map<string, double>> temp;
        map<string, double> temp2;
        temp2 = {
            {"Energy", this->transitions[index]["Energy"]},
            {"Wavelength", this->transitions[index]["Wavelength"]},
            {"Oscillation_Strength", this->transitions[index]["Oscillation_Strength"]}};
        temp[index] = temp2;    

        if (this->tdAsw && temp.size() == 0)
        {
            throw runtime_error("ERROR in G16LOGfile::getTransitions(): No transitions found in the log file.");
        };

        return temp;
    };
};

double G16LOGfile::getDipole(string axis)
{   
    if (this->dipoleStorage.size() == 0)
    {
        throw runtime_error("ERROR in G16LOGfile::getDipole(): No dipole found in the log file.");
    }    

    else if (axis == "tot")
    {
        return this->dipoleTot;
    }

    else if (axis == "x")
    {
        return this->dipoleX;
    }

    else if (axis == "y")
    {
        return this->dipoleY;
    }

    else if (axis == "z")
    {
        return this->dipoleZ;
    }

    else
    {
        throw runtime_error("ERROR in G16LOGfile::getDipole(): Invalid axis. Please, use 'tot', 'x', 'y' or 'z'.");
    };
};

// Function to user get the frequency of the calculation

void G16LOGfile::setNLO()
{   
    if ( this->polarStorageDip.size() == 0 )
    {
        cerr << "WARNING in G16LOGfile: Your molecule is symmetric. So your dipole is zero, and there is no dipole orientation." << endl;
    };

    if ( (this->polarStorageDip.size() == 0) && (this->polarStorageInp.size() == 0) )
    {
        throw runtime_error("ERROR in G16LOGfile::setNLO(): No NLO found in the log file.");
    };
    
    if (this->polarStorageDip.size() > 0) 
    {
        // get the last element of the polarStorage vector
        this->polarAuxiliaryDip = this->polarStorageDip[this->polarStorageDip.size() - 1];
        // create a stringstream object with polarAuxiliary
        stringstream sdip(polarAuxiliaryDip);
        // Store each line of the stringstream in the lines vector
        while (getline(sdip, line))
        {
            this->vecPolarDip.emplace_back(line);
        };
        //check if the last element of the vector lines is equal to "" or " " or "\n"
        if (this->vecPolarDip[vecPolarDip.size() - 1] == "" || this->vecPolarDip[vecPolarDip.size() - 1] == " " || this->vecPolarDip[vecPolarDip.size() - 1] == "\n")
        {
            // if true, remove the last element of the vector lines
            this->vecPolarDip.pop_back();
        };
    };
    if (this->polarStorageInp.size() == 0){
        throw runtime_error("ERROR in G16LOGfile::setNLO(): No NLO found in the log file.");
    }
    if (this->polarStorageInp.size() > 0)
    {   
        this->polarAuxiliaryInp = this->polarStorageInp[this->polarStorageInp.size() - 1];
        stringstream sinp(polarAuxiliaryInp);
        
        while (getline(sinp, line))
        {
            this->vecPolarInp.emplace_back(line);
        };
        if (this->vecPolarInp[vecPolarInp.size() - 1] == "" || this->vecPolarInp[vecPolarInp.size() - 1] == " " || this->vecPolarInp[vecPolarInp.size() - 1] == "\n")
        {
            this->vecPolarInp.pop_back();

        };
    }
};

vector<string> G16LOGfile::getNLO(string Orientation)
{   
    if (!this->polarAsw)
    {
        throw runtime_error("ERROR in G16LOGfile::getNLO(): No NLO found in the log file., Try using polarAsw=1.");
    };
    if(Orientation == "input")
    {
        return this->polarStorageInp;
    }
    
    if(Orientation == "dipole")
    {   
        return this->polarStorageDip;
    }
    else
    {
        throw runtime_error("ERROR in G16LOGfile::getNLO(): Invalid Orientation. Please, use 'input' or 'dipole'.");
    };
};

void G16LOGfile::setNLOFrequency()
{    
    if (this->dipFinder)
    {
        for (int i = 0; i < this->vecPolarDip.size(); i++)
        {
            if (this->vecPolarDip[i].find("Alpha(-w;w)") != string::npos)
            {
                this->Freq = this->vecPolarDip[i].substr(this->vecPolarDip[i].find("Alpha(-w;w)") + 14);
                this->Freq = this->Freq.substr(0, this->Freq.find("nm"));
                //convert Freq to double
                this->FreqDouble = stod(this->Freq);
                // add the frequency to the vecNLOFrec vector
                this->vecNLOFrec.emplace_back(this->FreqDouble);
            };
        };
    }

    else
    {
        for (int i = 0; i < this->vecPolarInp.size(); i++)
        {
            if (this->vecPolarInp[i].find("Alpha(-w;w)") != string::npos)
            {
                this->Freq = this->vecPolarInp[i].substr(this->vecPolarInp[i].find("Alpha(-w;w)") + 14);
                this->Freq = this->Freq.substr(0, this->Freq.find("nm"));
                //convert Freq to double
                this->FreqDouble = stod(this->Freq);
                // add the frequency to the vecNLOFrec vector
                this->vecNLOFrec.emplace_back(this->FreqDouble);
            };
        };
    };
};

vector<double> G16LOGfile::getNLOFrequency()
{   
    if (!this->polarAsw)
    {
        throw runtime_error("ERROR in G16LOGfile::getNLOFrequency(): No frequency found in the log file. Try using polarAsw=1.");
    }
    return this->vecNLOFrec;
    
};

void G16LOGfile::setAlpha()
{   
    string WhatPolar = "";
    vector<string> UsePolar;

    for( int o = 0; o < 2; o++){
        map<double, int> start, end;
        map<double,map<string,vector<string>>> FrequencyInfo;
        map<string,vector<string>> NLOInfo;
        vector<vector<string>> Alpha_0, Alpha_w;

        if (o==0){
            WhatPolar = "input";
            UsePolar = this->vecPolarInp;
        }
        else
        {
            WhatPolar = "dipole";
            UsePolar = this->vecPolarDip;
        }

        for (int f = 0; f < this->vecNLOFrec.size(); f++){
            double freqPrincipal = this->vecNLOFrec[f];

            for (int i = 0; i < UsePolar.size(); i++)
            {
                if (UsePolar[i].find("Alpha(0;0)") != string::npos)
                {
                    start.insert(make_pair(this->vecNLOFrec[0],i+2));
                    end.insert(make_pair(this->vecNLOFrec[0],i+10));
                }
                else if (UsePolar[i].find("Alpha(-w;w) w= ") != string::npos)
                {   
                    // OK
                    string Freq = UsePolar[i].substr(UsePolar[i].find("Alpha(-w;w)") + 14);
                    Freq = Freq.substr(0, Freq.find("nm"));
                    //convert Freq to double
                    double FreqDouble = stod(Freq);
                    if(freqPrincipal == FreqDouble)
                    {
                        start.insert(make_pair(FreqDouble,i+2));
                        end.insert(make_pair(FreqDouble,i+10));
                    }
                }
            }
        for (auto it = start.begin(); it != start.end(); ++it) 
        {   
            for(int i = start[it->first]; i < end[it->first]; i++)
            {   
                vector<string> T = this->customSplit(UsePolar[i]);         
                NLOInfo.insert(make_pair(T[0], vector<string>({T[1], T[2], T[3]})));
            };
            FrequencyInfo.insert(make_pair(it->first, NLOInfo));
            NLOInfo.clear();
        }    
    };
    this->Alpha.insert(make_pair(WhatPolar,FrequencyInfo));
    };
};


map<string,double> G16LOGfile::getAlpha(string orientation, string unit, double frequency)
{   
    map<string,double> temp;
    map<double,map<string,vector<string>>> alpha;

    std::transform(orientation.begin(), orientation.end(), orientation.begin(),[](unsigned char c){ return std::tolower(c); });
        
    if (orientation == "input"){
        alpha = this->Alpha[orientation];
    }
    else{
        alpha = this->Alpha["dipole"];
    }
    if (!this->polarAsw)
    {
        throw runtime_error("ERROR in G16LOGfile::getAlpha(): No NLO found in the log file., Try using polarAsw=1.");
    }

    //check if frequency is in the vecNLOFrec vector
    if (find(this->vecNLOFrec.begin(), this->vecNLOFrec.end(), frequency) == this->vecNLOFrec.end())
    {   
        string temp = "";

        for (int i = 0; i < this->vecNLOFrec.size(); i++)
        {
            temp += to_string(this->vecNLOFrec[i]) + ", ";
        }
        
        throw runtime_error("ERROR in G16LOGfile::getAlpha(): Frequency not found in the log file. Try: " + temp + "instead.");
    }
    
    //get the element with the frequency key from map this->Alpha
    //this->Alpha[frequency];

    //create a new map to match with user's unit. The first one is au, the second is esu and last one is SI.311g
    for (auto it = alpha[frequency].begin(); it != alpha[frequency].end(); ++it) 
    {   
        if (unit == "au")
        {   
            replace(it->second[0].begin(), it->second[0].end(), 'D', 'E');
            temp.insert(make_pair(it->first, stod(it->second[0])));
        }
        else if (unit == "esu")
        {   
            replace(it->second[1].begin(), it->second[1].end(), 'D', 'E');
            temp.insert(make_pair(it->first, stod(it->second[1])));
        }
        else if (unit == "SI")
        {   
            replace(it->second[2].begin(), it->second[2].end(), 'D', 'E');
            temp.insert(make_pair(it->first, stod(it->second[2])));
        }
        else
        {
            throw runtime_error("ERROR in G16LOGfile::getAlpha(): Invalid unit. Please, use 'au', 'esu' or 'SI'.");
        }
        
    };

    return temp;
};

void G16LOGfile::setBeta()
{   
    string WhatPolar = "";
    vector<string> UsePolar;
    //auto UsePolar = this->vecPolarDip;
    for (int o = 0; o < 2; o++){
        if (o==0){
            WhatPolar = "input";
            UsePolar = this->vecPolarInp;
        }
        else{
            WhatPolar = "dipole";
            UsePolar = this->vecPolarDip;
        }
        map<double, int> start, end, start2, end2;
        for (int f = 0; f < this->vecNLOFrec.size(); f++)
        {
            double freqPrincipal = this->vecNLOFrec[f];
            for (int i = 0; i < UsePolar.size(); i++)
            {
                if (UsePolar[i].find("Beta(0;0,0)") != string::npos)
                {   
                    start.insert(make_pair(this->vecNLOFrec[0],i+2));
                    end.insert(make_pair(this->vecNLOFrec[0],i+18));
                    start2.insert(make_pair(this->vecNLOFrec[0],i+2));
                    end2.insert(make_pair(this->vecNLOFrec[0],i+18));
                }
                else if (UsePolar[i].find("Beta(-w;w,0) w= ") != string::npos)
                { 
                    string Freq = UsePolar[i].substr(UsePolar[i].find("Beta(-w;w,0)") + 15);
                    Freq = Freq.substr(0, Freq.find("nm"));
                    double FreqDouble = stod(Freq);
                    if(freqPrincipal == FreqDouble)
                    {
                        start.insert(make_pair(FreqDouble,i+2));
                        end.insert(make_pair(FreqDouble,i+26));
                    }
                }
                else if (UsePolar[i].find("Beta(-2w;w,w) w= ") != string::npos)
                { 
                    string Freq = UsePolar[i].substr(UsePolar[i].find("Beta(-2w;w,w)") + 16);
                    Freq = Freq.substr(0, Freq.find("nm"));
                    //convert Freq to double
                    double FreqDouble = stod(Freq);
                    if(freqPrincipal == FreqDouble)
                    {
                        start2.insert(make_pair(FreqDouble,i+2));
                        end2.insert(make_pair(FreqDouble,i+26));
                    }
                }

            }
        }
        map<double,map<string,vector<string>>> FrequencyInfo, FrequencyInfo2;
        map<string,vector<string>> NLOInfo;
        vector<vector<string>> Beta_0, Beta_w, Beta_2w;
        for (auto it = start.begin(); it != start.end(); ++it) 
        {   
            for(int i = start[it->first]; i < end[it->first]; i++)
            {   vector<string> T = this->customSplit(UsePolar[i]);
                if( T[0] == "||" && T[1] == "(z)"){
                    NLOInfo.insert(make_pair(T[0]+T[1], vector<string>({T[2], T[3], T[4]})));
                }   
                else{
                    NLOInfo.insert(make_pair(T[0], vector<string>({T[1], T[2], T[3]})));
                }         
            };
            FrequencyInfo.insert(make_pair(it->first, NLOInfo));
            NLOInfo.clear();
        }    
        this->Beta.insert(make_pair(WhatPolar, FrequencyInfo));

        for (auto it = start2.begin(); it != start2.end(); ++it) 
        {   
            for(int i = start2[it->first]; i < end2[it->first]; i++)
            {   vector<string> T = this->customSplit(UsePolar[i]);         
                if( T[0] == "||" && T[1] == "(z)"){
                    NLOInfo.insert(make_pair(T[0]+T[1], vector<string>({T[2], T[3], T[4]})));
                }   
                else{
                    NLOInfo.insert(make_pair(T[0], vector<string>({T[1], T[2], T[3]})));
                }         
            };
            FrequencyInfo2.insert(make_pair(it->first, NLOInfo));
            NLOInfo.clear();
        }    
        this->Beta2.insert(make_pair(WhatPolar, FrequencyInfo2));

    };
};


void G16LOGfile::setVibFrequencies()
{   
    if ( this->vibFrequenciesStorage.size() == 0 )
    {
        this->vibFrequencies.emplace_back(0.0);
    };

    if ( this->vibFrequenciesStorage.size() > 0 )
    {
        for (int i = 0; i < this->vibFrequenciesStorage.size(); i++)
        {   
            stringstream ss(this->vibFrequenciesStorage[i]);
            string line;
            while (getline(ss, line))
            {
                if (line.find("Frequencies --") != string::npos)
                { 
                    istringstream iss(line);                    
                    vector<string> results((istream_iterator<string>(iss)), istream_iterator<string>());

                    for (int j = 2; j < results.size(); j++)
                    {
                        this->vibFrequencies.emplace_back(stod(results[j])); 
                    };

                };
            };
        };
    };
};

vector<double> G16LOGfile::getVibFrequencies()
{
    // cm^-1
    return this->vibFrequencies; // cm^-1
};

void G16LOGfile::setPrincipalAxesInertia()
{
    // Ensure empty on entry; if parsing fails we will keep it empty
    this->vecPrincipalAxesInertia.clear();

    stringstream ss(this->principalAxisSTR);
    string line;
    bool parsed = false;

    while (getline(ss, line))
    {
        if (line.find("Eigenvalues --") != string::npos)
        {
            try
            {
                vector<string> results;
                {
                    istringstream iss(line);
                    for (string w; iss >> w; )
                        results.push_back(w);
                }

                if (results.size() >= 5)
                {
                    double ix = stod(results[2]);
                    double iy = stod(results[3]);
                    double iz = stod(results[4]);

                    this->vecPrincipalAxesInertia.push_back(ix);
                    this->vecPrincipalAxesInertia.push_back(iy);
                    this->vecPrincipalAxesInertia.push_back(iz);
                    parsed = true;
                }
                else if (results.size() >= 3)
                {
                    string raw = results[2];

                    vector<string> base;
                    {
                        size_t start = 0;
                        size_t pos;
                        while ((pos = raw.find('.', start)) != string::npos)
                        {
                            base.push_back(raw.substr(start, pos - start));
                            start = pos + 1;
                        }
                        base.push_back(raw.substr(start));
                    }

                    if (base.size() >= 4)
                    {
                        string inertia_x = base[0] + "." + base[1].substr(0, min<size_t>(5, base[1].size()));
                        string inertia_y = base[1].substr(min<size_t>(5, base[1].size())) + "." + base[2].substr(0, min<size_t>(5, base[2].size()));
                        string inertia_z = base[2].substr(min<size_t>(5, base[2].size())) + "." + base[3].substr(0, min<size_t>(5, base[3].size()));

                        double ix = stod(inertia_x);
                        double iy = stod(inertia_y);
                        double iz = stod(inertia_z);

                        this->vecPrincipalAxesInertia.push_back(ix);
                        this->vecPrincipalAxesInertia.push_back(iy);
                        this->vecPrincipalAxesInertia.push_back(iz);
                        parsed = true;
                    }
                }
            }
            catch (const std::exception &)
            {
                // on any error leave vector empty and return
                this->vecPrincipalAxesInertia.clear();
                return;
            }

            // Stop after first successful/evaluated Eigenvalues line
            if (parsed) return;
        }
    }

    // if nothing parsed, ensure vector is empty (as requested)
    if (!parsed) this->vecPrincipalAxesInertia.clear();
};

// Bug 6: thermochemistry getters raise instead of returning a silent 0.0.
// needSection: the value comes from Gaussian's thermochemistry block (ZPE, H, S, G), so the link must have one.
void G16LOGfile::requireThermo(const string& name, bool needSection)
{
    if (!this->thermoAsw)
    {
        throw runtime_error("ERROR in G16LOGfile::" + name + "(): thermochemistry not read; open the log with thermoAsw=True.");
    };
    if (needSection && !this->thermoFound)
    {
        throw runtime_error("ERROR in G16LOGfile::" + name + "(): no thermochemistry in this link (no frequency calculation).");
    };
};

double G16LOGfile::getZPE()
{   
    this->requireThermo("getZPE", true);
    // hartree


    return this->ZPE;
};

double G16LOGfile::getZPVE()
{   
    this->requireThermo("getZPVE", true);
    // kcal/mol
    return this->ZPVE;
};

double G16LOGfile::getH()
{
    this->requireThermo("getH", true);
    // hartree
    return this->H;
};

double G16LOGfile::getG()
{
    this->requireThermo("getG", true);
    // hartree
    return this->G;
};

double G16LOGfile::getS()
{
    this->requireThermo("getS", true);
    // cal/(mol*K)
    return this->S;
};

double G16LOGfile::get_qEle()
{   
    this->requireThermo("get_qEle", false);
    return this->qEle;
};

void G16LOGfile::set_qVib(double Temperature)
{   
    double thetha_v = 0.0;
    double upper, lower;

    this->qVib = 1.0;

    if (this->vibFrequencies.size() == 0)
    {
        this->qVib = 1.0;
    }

    else
    {
        for (int i = 0; i < this->vibFrequencies.size(); i++)
        {
            if (this->vibFrequencies[i] <= 0)
            {
                continue;
            };
        
            thetha_v = (this->pt.getConstant("h") * this->vibFrequencies[i] * this->pt.getConstant("C"))/(this->pt.getConstant("k_B"));

            double upper = 1.0;
            double lower = 1.0 - exp(-thetha_v/(Temperature));

            thetha_v = 0.0;
            this->qVib *= upper/lower;
        };
    };
};

void G16LOGfile::set_thetha_r()
{   
    if (this->vecPrincipalAxesInertia.size() == 0)
    {
        this->thetha_r = 1.0;
    }

    else
    {
        double inertia_x = this->vecPrincipalAxesInertia[0]*this->pt.getConversion("amu_to_kg_m2"); // kg*m^2
        double inertia_y = this->vecPrincipalAxesInertia[1]*this->pt.getConversion("amu_to_kg_m2"); // kg*m^2
        double inertia_z = this->vecPrincipalAxesInertia[2]*this->pt.getConversion("amu_to_kg_m2"); // kg*m^2

        if (! this->isLinear)
        {
            double thetha_x = pow(this->pt.getConstant("h"), 2) / (8 * pow(this->pt.getConstant("PI"), 2) * this->pt.getConstant("k_B") * inertia_x);
            double thetha_y = pow(this->pt.getConstant("h"), 2) / (8 * pow(this->pt.getConstant("PI"), 2) * this->pt.getConstant("k_B") * inertia_y);
            double thetha_z = pow(this->pt.getConstant("h"), 2) / (8 * pow(this->pt.getConstant("PI"), 2) * this->pt.getConstant("k_B") * inertia_z);

            this->vecThetha_r = {thetha_x, thetha_y, thetha_z};
        }

        else
        {
            this->thetha_r = pow(this->pt.getConstant("h"), 2) / (8 * pow(this->pt.getConstant("PI"), 2) * this->pt.getConstant("k_B") * inertia_y);
        };
    };
};

void G16LOGfile::set_qRot(double Temperature)
{

    if (this->vecPrincipalAxesInertia.size() == 0)
    {
        this->qRot = 1.0;
    }

    else
    {
        if (this->isLinear)
        {
            {   
                //this->qRot = (Temperature)/(this->thetha_r);
                this->qRot = (Temperature)/(this->sigma_r * this->thetha_r);
            }
        }
        else
        {
            double f1 = pow(this->pt.getConstant("PI"), 0.5)/this->sigma_r;
            //double f1 = sqrt(pow(this->PI, 0.5));
            double f2 = pow(Temperature, 1.5);
            double f3 = pow((this->vecThetha_r[0]*this->vecThetha_r[1]*this->vecThetha_r[2]), 0.5);

            this->qRot = f1 * (f2/f3);
        }
    };
};

void G16LOGfile::set_qTrans(double Temperature)
{
    double mass = this->mol.getMolecularMass()*this->pt.getConversion("amu_to_kg"); // kg

    double f1 = pow((2 * this->pt.getConstant("PI") * mass * this->pt.getConstant("k_B") * Temperature) / (pow(this->pt.getConstant("h"), 2)), 1.5);
    double f2 = (this->pt.getConstant("k_B") * Temperature) / this->pt.getConstant("P_0");

    this->qTrans = f1 * f2;
};

void G16LOGfile::set_qTot()
{
    this->qTot = this->qEle * this->qTrans * this->qRot * this->qVib;
};

double G16LOGfile::get_sigmaR()
{
    this->requireThermo("get_sigmaR", false);
    return this->sigma_r;
};

double G16LOGfile::get_qTrans(double Temperature)
{
    this->requireThermo("get_qTrans", false);
    this->set_qTrans(Temperature);
    return this->qTrans;
};

double G16LOGfile::get_qTot(double Temperature)
{
    this->requireThermo("get_qTot", false);
    this->get_qEle();
    this->set_qVib(Temperature);
    this->set_qRot(Temperature);
    this->set_qTrans(Temperature);
    this->set_qTot();
    return this->qTot;
};

double G16LOGfile::getLinkSize()
{
    return this->linkRanges.size();
};

double G16LOGfile::get_qRot(double Temperature)
{
    this->requireThermo("get_qRot", false);
    this->set_qRot(Temperature);
    return this->qRot;
};

double G16LOGfile::get_qVib(double Temperature)
{
    this->requireThermo("get_qVib", false);
    this->set_qVib(Temperature);
    return this->qVib;
};

void G16LOGfile::setIsLinear()
{
    int count = 0;
    for (int i = 0; i < this->vibFrequencies.size(); i++)
        {
            if (this->vibFrequencies[i] > 0)
            {
                count++;
            }
        }
    
    if (count > 1)
    {
        this->isLinear = false;
    }
    else
    {
        this->isLinear = true;
    }
};

map<string,double> G16LOGfile::getBeta(string orientation, string unit, double frequency, bool BSHG)
{   
    
    map<double,map<string,vector<string>>> beta;
    std::transform(orientation.begin(), orientation.end(), orientation.begin(),[](unsigned char c){ return std::tolower(c); });

    if (BSHG){
       beta = this->Beta2[orientation];
    }
    else
    {
        beta = this->Beta[orientation];
    }
    map<string,double> temp;
    if (!this->polarAsw)
    {
        throw runtime_error("ERROR in G16LOGfile::getBeta(): No NLO found in the log file., Try using polarAsw=1.");
    }
    //check if frequency is in the vecNLOFrec vector
    if (find(this->vecNLOFrec.begin(), this->vecNLOFrec.end(), frequency) == this->vecNLOFrec.end())
    {   
        string temp = "";
        for (int i = 0; i < this->vecNLOFrec.size(); i++)
        {
            temp += to_string(this->vecNLOFrec[i]) + ", ";
        }
        throw runtime_error("ERROR in G16LOGfile::getBeta(): Frequency not found in the log file. Try: " + temp + "instead.");
    }
    for (auto it = beta[frequency].begin(); it != beta[frequency].end(); ++it) 
    {   
        if (unit == "au")
        {   
            replace(it->second[0].begin(), it->second[0].end(), 'D', 'E');
            temp.insert(make_pair(it->first, stod(it->second[0])));
        }
        else if (unit == "esu")
        {   
            replace(it->second[1].begin(), it->second[1].end(), 'D', 'E');
            temp.insert(make_pair(it->first, stod(it->second[1])));
        }
        else if (unit == "SI")
        {   
            replace(it->second[2].begin(), it->second[2].end(), 'D', 'E');
            temp.insert(make_pair(it->first, stod(it->second[2])));
        }
        else
        {
            throw runtime_error("ERROR in G16LOGfile::getBeta(): Invalid unit. Please, use 'au', 'esu' or 'SI'.");
        }   
    };
    return temp;
};

void G16LOGfile::setGamma()
{   
    string WhatPolar = "";
    vector<string> UsePolar;
    //auto UsePolar = this->vecPolarDip;
    for (int o = 0; o < 2; o++){
        if (o==0){
            WhatPolar = "input";
            UsePolar = this->vecPolarInp;
        }
        else{
            WhatPolar = "dipole";
            UsePolar = this->vecPolarDip;
        }
        map<double, int> start, end, start2, end2;
        for (int f = 0; f < this->vecNLOFrec.size(); f++)
        {
            double freqPrincipal = this->vecNLOFrec[f];
            for (int i = 0; i < UsePolar.size(); i++)
            {
                if (UsePolar[i].find("Gamma(0;0,0,0)") != string::npos)
                {   
                    
                    start.insert(make_pair(this->vecNLOFrec[0],i+2));
                    end.insert(make_pair(this->vecNLOFrec[0],i+19));
                    start2.insert(make_pair(this->vecNLOFrec[0],i+2));
                    end2.insert(make_pair(this->vecNLOFrec[0],i+19));
                }
                else if (UsePolar[i].find("Gamma(-w;w,0,0) w= ") != string::npos)
                { 
                    string Freq = UsePolar[i].substr(UsePolar[i].find("Gamma(-w;w,0,0)") + 18);
                    Freq = Freq.substr(0, Freq.find("nm"));
                    double FreqDouble = stod(Freq);
                    if(freqPrincipal == FreqDouble)
                    {
                        start.insert(make_pair(FreqDouble,i+2));
                        end.insert(make_pair(FreqDouble,i+40));
                    }
                }
                else if (UsePolar[i].find("Gamma(-2w;w,w,0) w= ") != string::npos)
                { 
                    string Freq = UsePolar[i].substr(UsePolar[i].find("Gamma(-2w;w,w,0)") + 19);
                    Freq = Freq.substr(0, Freq.find("nm"));
                    //convert Freq to double
                    double FreqDouble = stod(Freq);
                    if(freqPrincipal == FreqDouble)
                    {
                        start2.insert(make_pair(FreqDouble,i+2));
                        end2.insert(make_pair(FreqDouble,i+58));
                    }
                }

            }
        }
        map<double,map<string,vector<string>>> FrequencyInfo, FrequencyInfo2;
        map<string,vector<string>> NLOInfo;
        //vector<vector<string>> Gamma_0, Gamma_w, Gamma_2w;
        for (auto it = start.begin(); it != start.end(); ++it) 
        {   
            for(int i = start[it->first]; i < end[it->first]; i++)
            {   vector<string> T = this->customSplit(UsePolar[i]);
                NLOInfo.insert(make_pair(T[0], vector<string>({T[1], T[2], T[3]})));        
            };
            FrequencyInfo.insert(make_pair(it->first, NLOInfo));
            NLOInfo.clear();
        }    
        this->Gamma.insert(make_pair(WhatPolar, FrequencyInfo));

        for (auto it = start2.begin(); it != start2.end(); ++it) 
        {   
            for(int i = start2[it->first]; i < end2[it->first]; i++)
            {   vector<string> T = this->customSplit(UsePolar[i]);         
                NLOInfo.insert(make_pair(T[0], vector<string>({T[1], T[2], T[3]})));       
            };
            FrequencyInfo2.insert(make_pair(it->first, NLOInfo));
            NLOInfo.clear();
        }    
        this->Gamma2.insert(make_pair(WhatPolar, FrequencyInfo2));

   };
// Print this->Gamma2 on terminal
};

map<string,double> G16LOGfile::getGamma(string orientation, string unit, double frequency, bool GSHG)
{   
    std::transform(orientation.begin(), orientation.end(), orientation.begin(),[](unsigned char c){ return std::tolower(c); });

    map<double,map<string,vector<string>>> gamma;
    if (GSHG){
       gamma = this->Gamma2[orientation];
    }
    else
    {
        gamma = this->Gamma[orientation];
    }
    map<string,double> temp;
    if (!this->polarAsw)
    {
        throw runtime_error("ERROR in G16LOGfile::getGamma(): No NLO found in the log file., Try using polarAsw=1.");
    }
    //check if frequency is in the vecNLOFrec vector
    if (find(this->vecNLOFrec.begin(), this->vecNLOFrec.end(), frequency) == this->vecNLOFrec.end())
    {   
        string temp = "";
        for (int i = 0; i < this->vecNLOFrec.size(); i++)
        {
            temp += to_string(this->vecNLOFrec[i]) + ", ";
        }
        throw runtime_error("ERROR in G16LOGfile::getGamma(): Frequency not found in the log file. Try: " + temp + "instead.");
    }
    for (auto it = gamma[frequency].begin(); it != gamma[frequency].end(); ++it) 
    {   
        if (unit == "au")
        {   
            replace(it->second[0].begin(), it->second[0].end(), 'D', 'E');
            temp.insert(make_pair(it->first, stod(it->second[0])));
        }
        else if (unit == "esu")
        {   
            replace(it->second[1].begin(), it->second[1].end(), 'D', 'E');
            temp.insert(make_pair(it->first, stod(it->second[1])));
        }
        else if (unit == "SI")
        {   
            replace(it->second[2].begin(), it->second[2].end(), 'D', 'E');
            temp.insert(make_pair(it->first, stod(it->second[2])));
        }
        else
        {
            throw runtime_error("ERROR in G16LOGfile::getGamma(): Invalid unit. Please, use 'au', 'esu' or 'SI'.");
        }   
    };
    return temp;
};


vector<string> G16LOGfile::customSplit(string str, char separator) 
{   
    vector<string> tokens;
    istringstream iss(str);
    string token;

    while (getline(iss, token, separator)) 
    {
        if (!token.empty()) {  // Skip empty tokens
            tokens.push_back(token);
        }
    };
    return tokens;
};

string G16LOGfile::toStr()
{
    return "G16LOGFile: Calculation of " + this->str_filePath.substr(this->str_filePath.find_last_of("/") + 1) + " done in " + this->info + ", with the level of theory " + this->method + "/" + this->basisValue + " and " + "SCF energy of " + to_string(this->scfValue) + " Hartrees.";
};




//!----------------------- Destructor -----------------------//

G16LOGfile::~G16LOGfile() noexcept
{
    // Reset flags and simple members
    ntFound = false;
    stdFound = false;
    scfConvergence = true;
    dipFinder = false;

    // Integers / indices
    charge = 0;
    multiplicity = 0;
    scf = scfC = aHomoFinder = aLumoFinder = bHomoFinder = bLumoFinder = dipoleFinder = cpFinder = tdFinder = polarFinder = chargeMultiFinder = normalT = stdT = starterSCF = endSCF = starterMethod = basis = 0;

    // Doubles
    scfValue = 0.0;
    aHomoValue = 0.0;
    aLumoValue = 0.0;
    dipoleTot = dipoleX = dipoleY = dipoleZ = 0.0;
    ZPE = ZPVE = H = G = S = qEle = 0.0;
    qVib = qRot = qTrans = qTot = thetha_r = FreqDouble = 0.0;
    sigma_r = 1.0;
    thetha_r = 0.0;

    // Clear strings / string buffers
    moleculeSTR.clear();
    str_filePath.clear();
    method.clear();
    basisValue.clear();
    info.clear();
    linkStorageSTD.clear();
    cpSTR.clear();
    polarAuxiliaryDip.clear();
    polarAuxiliaryInp.clear();

    // Clear stringstreams
    logfile.str("");
    logfile.clear();

    // Clear containers (vectors, maps, etc.)
    linkRanges.clear();
    fileText.clear();
    dipoleStorage.clear();
    aHomoStorage.clear();
    aLumoStorage.clear();
    bHomoStorage.clear();
    bLumoStorage.clear();
    iptStorage.clear();
    stdStorage.clear();
    tdStorage.clear();
    polarStorageInp.clear();
    polarStorageDip.clear();
    vecPolarDip.clear();
    vecPolarInp.clear();
    vecNLOFrec.clear();
    vecPrincipalAxesInertia.clear();
    vibFrequenciesStorage.clear();
    vibFrequencies.clear();
    vecThetha_r.clear();

    Orbitals.clear();
    bOrbitals.clear();
    Occupied.clear();
    Unoccupied.clear();
    bOccupied.clear();
    bUnoccupied.clear();

    transitions.clear();

    // Clear NLO maps
    Alpha.clear();
    Beta.clear();
    Beta2.clear();
    Gamma.clear();
    Gamma2.clear();

    // Clear any auxiliary parsed strings
    aHomoStorageSTR.clear();
    aLumoStorageSTR.clear();
    bHomoStorageSTR.clear();
    bLumoStorageSTR.clear();
    polarSTR.clear();
    moleculeSTR.clear();

    // Clear molecule
    mol.clear();
}

//!----------------------- Notepad -----------------------//

// TODO:

// TODO:getGradient
// TODO:getTransitions_str    // Create a vector to store the lines of the stringstream
// TODO:getWavelengths
// TODO:getSymmetries
// TODO:getSymmetry
// TODO:getOscillatorForce
// TODO:getTransContributions
// TODO:destructor for streamstrings sdip and sinp

//! BUGS:


