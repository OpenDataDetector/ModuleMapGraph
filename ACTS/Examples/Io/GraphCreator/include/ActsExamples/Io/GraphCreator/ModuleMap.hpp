#pragma once

#include "TObject.h"

#include <map>
#include <utility>

namespace ActsExamples {

struct ModulePair {
    unsigned int occurence;
    float z0max;
    float z0min;
    float dphimax;
    float dphimin;
    float phiSlopemax;
    float phiSlopemin;
    float detamax;
    float detamin;

    ModulePair() : occurence(0),
      z0max(-999), z0min(999),
      dphimax(-999), dphimin(999),
      phiSlopemax(-999), phiSlopemin(999),
      detamax(-999), detamin(999) {}
  };


class ModuleMap : public TObject
{
    public:
        bool Insert(const int long& mod1, const int long& mod2, const ModulePair& modPair);
        bool AddLinkOccurence(const int long& mod1, const int long& mod2, 
                              const float& z0, const float& dphi, 
                              const float& phiSlope, const float& deta);
        bool Contains(const int long& mod1, const int long& mod2);
        const ModulePair& At(const int long& mod1, const int long& mod2) const;
        void Merge(const ModuleMap& mm);
        const std::map< std::pair<int long, int long> , ModulePair >& Map() const {return m_ModMap;};

    private:
        std::map< std::pair<int long, int long> , ModulePair > m_ModMap;

    ClassDef(ModuleMap,1); 
};

}