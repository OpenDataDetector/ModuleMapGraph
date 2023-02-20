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
    vertex () {}
    vertex (const T&, const T&, const T&, const T&);

    T& r () {return _r;}
    T& phi () {return _phi;}
    T& z () {return _z;}
    int& hit_id () {return _hit_id;}
};

#endif
