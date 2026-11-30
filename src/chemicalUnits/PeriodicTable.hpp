//   MoleKing //
//
//   File:        [PeriodicTable.hpp]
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


#ifndef PeriodicTable_hpp
#define PeriodicTable_hpp

#include <stdio.h>
#include <map>
#include <iterator>
#include <string>
#include <stdexcept>

using namespace std;


class PeriodicTable{
    private:
    map<string, int> symbolMap;
    map<string, double> massMap;
    map<string, double> radiiMap;
    map<string, string> ColorMap;
    map<string, double> ConstantMap;
    map<string, double> ConversionMap;

    public:
    PeriodicTable();
    ~PeriodicTable();

    // One table shared by all of MoleKing's C++ code: built once (on first use), then only read.
    // Building a table costs ~500 map insertions, so creating one per atom was the main cost.
    static const PeriodicTable& shared();

    // " bR\n" -> "Br": removes leading spaces and trailing line endings, then normalises the letter case
    // (Psi4 prints "BR"). Any other non-letter character raises invalid_argument (never guessed).
    static string normalizeSymbol(const string& symbol);

    // Spelling used as table key: the symbol itself if the table has it exactly
    // (e.g. the lowercase "dice_ghost_label"), otherwise normalizeSymbol(symbol).
    string canonicalSymbol(const string& symbol) const;

    // Lookups only read the maps (const). Unknown symbols/numbers throw invalid_argument
    // (ValueError in Python) in getAtomicNumber and getSymbol; the other getters return 0 / "".
    int getAtomicNumber(const string& symbol) const;
    double getAtomicMass(const string& symbol) const;
    string getSymbol(int atomicNumber) const;
    double getCovalentRadii(const string& symbol) const;
    double getConstant(const string& constantName) const;
    double getConversion(const string& conversionName) const;
    string getColor(const string& symbol) const;
};

#endif /* PeriodicTable_hpp */
