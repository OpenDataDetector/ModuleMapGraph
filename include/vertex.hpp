/***************************************************************
 * Tracking project library - L2IT
 * Trace reconstruction in LHC
 * copyright © 2022,2023 ROUGIER Charline
 * copyright © 2022,2023 COLLARD Christophe
 * copyright © 2022,2023 Centre National de la Recherche Scientifique
 * copyright © 2022,2023 Laboratoire des 2 Infinis de Toulouse (L2IT)
 ***************************************************************/

#ifndef __cplusplus
#error Must use C++ for the type vector
#endif

#ifndef __vertex_hpp
#define __vertex_hpp

#ifndef __string
#include <string>
#endif

template <class T> class graph;

//=============================
template <class T> class vertex
//=============================
{
  template<class Tf> friend void graph<Tf>::save (const std::string&, const std::string&);

  protected:
    T _r;
    T _phi;
    T _z;
    int _hit_id;

  public:
    vertex () {_r = _phi = _z = _hit_id = 0;}
    vertex (const T&, const T&, const T&, const T&);

    T& r () {return _r;}
    T& phi () {return _phi;}
    T& z () {return _z;}
    int& hit_id () {return _hit_id;}
};

#endif
