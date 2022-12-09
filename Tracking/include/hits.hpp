/*! \class hits
    \brief hits library \n

    \htmlonly 
    <FONT color="#838383">

    insert license
    </FONT>
    \endhtmlonly

    Hits are a set of \ref hit data. Each hit belong to a unique \ref particle which is identified by a unique \ref particle_id  \n
    Data are stored in root format.

    \authors copyright \htmlonly &#169; \endhtmlonly 2022 Christophe COLLARD \n
             copyright \htmlonly &#169; \endhtmlonly 2022 Charline Rougier \n
             copyright \htmlonly 2022 Centre National de la Recherche Scientifique \endhtmlonly \n
             copyright \htmlonly 2022 Universit&#233; Paul Sabatier, Toulouse 3 \endhtmlonly \n
             copyright \htmlonly &#169; 1999, 2000, 2001, 2002, 2003, 2004, 2005, 2006, 2007 Laboratoire des 2 infinis de Toulouse (L2ITV) \endhtmlonly \n
             copyright \htmlonly &#169; 2012 Centre d'Elaboration de Mat&#233;riaux et d'Etudes Structurales (CEMES - CNRS) \endhtmlonly \n
    \version 1.1
    \date 2022
    \bug none
    \warning none
*/

#ifndef __cplusplus
#error Must use C++ for the type vector
#endif

#ifndef __iostream
#include <iostream>
#endif

#ifndef __fstream
#include <fstream>
#endif

#ifndef __assert_h
#include <assert.h>
#endif

#ifndef __vector
#include <vector>
#endif

#ifndef __TFile_h
#include <TFile.h>
#endif

#ifndef __TTree_h
#include <TTree.h>
#endif

#ifndef __boost_type_index_hpp
#include <boost/type_index.hpp>
#endif

#ifndef __hit
#include <hit>
#endif

//===========================
template <class T> class hits
//===========================
{
  private:
    std::multimap<uint64_t, hit<T>> _HitsMap;

    // particles properties for std root files compatibility only
    std::vector<int>* hit_id;
    std::vector<T> *x, *y, *z;
//    vector<T> *vx, *vy, *vz;
//    vector<T> *x_v, *y_v, *z_v;
    std::vector<int long>* particle_id;
//    vector<T>* pt_particle;
//    vector<T>* eta_particle;
//    vector<T> *vx_particle, *vy_particle;
//    std::vector<uint64_t>* athena_moduleId;
//    vector<int>* index;
//    vector<int long>* barcode;
//    vector<int>* subevent;
//    vector<int>* particle_pdgId;
    std::vector<uint64_t>* module_ID;
    void allocate_memory();
    void create_multimap();

  public:
    hits ();
    hits (long int);
    ~hits ();

//    particle& operator [] (long int) const;     // returns the address of an element
    hits& operator = (const hits<T>&);
    template <class Tf> friend bool operator == (const hits<Tf>&, const hits<Tf>&);
    template <class Tf> friend bool operator != (const hits<Tf>&, const hits<Tf>&);

    inline std::_Rb_tree_iterator <std::pair <const uint64_t, hit<T> > > begin() {return _HitsMap.begin();}
    inline std::_Rb_tree_iterator <std::pair <const uint64_t, hit<T> > > end() {return _HitsMap.end();}
    std::pair<std::_Rb_tree_iterator<std::pair<const long unsigned int, hit<float> > >, std::_Rb_tree_iterator<std::pair<const long unsigned int, hit<float> > > > equal_range (const uint64_t module) {return _HitsMap.equal_range(module);}
    // overload for iostream
    template <class Tf> friend std::ostream& operator << (std::ostream&, const hits<Tf>&);
//    friend istream& operator >> (istream&, const particle&);

    void branch (TTree*);
    void set_branch_address (TTree*);
    void save_TTree (std::string);
    void read_TTree (std::string);
    void push_back (hit<T>&);
    void save_csv (std::string);
    void read_csv (std::string);
    void read_csv_once (std::string);
};
