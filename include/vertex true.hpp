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

#ifndef __vertex_true_hpp
#define __vertex_true_hpp

#ifndef __vectex
#include <vertex>
#endif

template <class T> class graph_true;

//=====================================================
template <class T> class vertex_true : public vertex<T>
//=====================================================
{
  template<class Tf> friend void graph_true<Tf>::save (const std::string&, const std::string&);

  protected:
    float _pt_particle;
    float _eta;

  public:
    vertex_true () : vertex<T>() {_pt_particle = _eta = 0;}
    T& pt_particle () {return _pt_particle;}
    T& eta () {return _eta;}
};

#endif
