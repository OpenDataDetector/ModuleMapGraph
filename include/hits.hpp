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

#ifndef __TTree_hits
#include <TTree hits>
#endif


//===========================
template <class T> class hits
//===========================
{
  private:
    int _size;
//    int _event_id;
    TTree_hits<T> _TTreeHits;
    std::multimap<uint64_t, hit<T>> _HitsMap;
    std::multimap<uint64_t, int> _moduleID_TTreeHits_map;
    std::multimap<uint64_t, int> _particleID_TTreeHits_map;

  public:
    hits ();
    hits (TTree_hits<T>&);  // cast conversion TTree_hits -> hits
    ~hits () {}

    operator TTree_hits<T> (); // cast conversion hits -> TTree_hits
    hits& operator = (const hits<T>&);
    hits& operator += (const hit<T>&);
    template <class Tf> friend bool operator == (const hits<Tf>&, const hits<Tf>&);
    template <class Tf> friend bool operator != (const hits<Tf>&, const hits<Tf>&);

    int size () {return _size;}
    inline std::_Rb_tree_iterator <std::pair <const uint64_t, hit<T> > > begin() {return _HitsMap.begin();}
    inline std::_Rb_tree_iterator <std::pair <const uint64_t, hit<T> > > end() {return _HitsMap.end();}
    inline std::pair<std::_Rb_tree_iterator<std::pair<const uint64_t, hit<T> > >, std::_Rb_tree_iterator<std::pair<const uint64_t, hit<T> > > > equal_range (const uint64_t& module) {return _HitsMap.equal_range(module);}
    inline std::pair<std::_Rb_tree_iterator<std::pair<const uint64_t, int>>, std::_Rb_tree_iterator<std::pair<const uint64_t, int>>> moduleID_equal_range (const uint64_t& module) {return _moduleID_TTreeHits_map.equal_range(module);}
    // overload for iostream
    template <class Tf> friend std::ostream& operator << (std::ostream&, const hits<Tf>&);
//    friend istream& operator >> (istream&, const particle&);

//    inline int& event_id () {return _event_id;}

    template <class Tf> friend int define_region (const hit<Tf>& source, const hit<Tf>&);

    void save_root (const std::string&);
    inline void read_root (const std::string&);
//    inline void read_root (const std::string& filename) {_TTreeHits.read(filename);}
    void save_csv (const std::string&);
    void read_csv (const std::string&);
    void read_csv_once (const std::string&);
};
