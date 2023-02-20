#ifndef __cplusplus
#error Must use C++ for the type vector
#endif

#ifndef __vertex_true_hpp
#define __vertex_true_hpp

#ifndef __vectex
#include <vertex>
#endif

//template <class T> class graph_true;

//=====================================================
template <class T> class vertex_true : public vertex<T>
//=====================================================
{
//  template<class Tf> friend void graph_true<Tf>::save (const std::string&, const std::string&);

  protected:
    float _pt_particle;
    float _eta;

  public:
    vertex_true () : vertex<T>() {}
    T& pt_particle () {return _pt_particle;}
    T& eta () {return _eta;}
};

#endif
