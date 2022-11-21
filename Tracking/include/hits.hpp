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

#ifndef __hits_hpp
#define __hits_hpp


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

using namespace std;

//===========================
template <class T> class hits
//===========================
{
  private:
    // correspondance between eventID and storage position
    vector<int> subevent_table;

    // particles properties
    vector<int>* hit_id;
    vector<T> *x, *y, *z;
    vector<T> *vx, *vy, *vz;
    vector<T> *x_v, *y_v, *z_v;
    vector<int long>* particle_id;
    vector<T>* pt_particle;
    vector<T>* eta_particle;
    vector<T> *vx_particle, *vy_particle;
    vector<int long>* athena_moduleId;
    vector<int>* index;
    vector<int long>* barcode;
    vector<int>* subevent;
    vector<int>* particle_pdgId;

  public:
    hits ();
    hits (long int);
    ~hits ();

//    particle& operator [] (long int) const;     // returns the address of an element
    hits& operator = (const hits<T>&);
    template <class Tf> friend bool operator == (const hits<Tf>&, const hits<Tf>&);
    template <class Tf> friend bool operator != (const hits<Tf>&, const hits<Tf>&);

    // overload for iostream
    template <class Tf> friend ostream& operator << (ostream&, const hits<Tf>&);
//    friend istream& operator >> (istream&, const particle&);

    void branch (TTree*);
    void set_branch_address (TTree*);
    void save_TTree (string);
    void read_TTree (string);
    void push_back (hit<T>&);
    void save_csv (string);
    void read_csv (string);
    void read_csv_once (string);
};

#endif
