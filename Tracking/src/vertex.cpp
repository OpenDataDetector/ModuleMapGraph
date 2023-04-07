#ifndef __vertex_hpp
#include "vertex.hpp"
#endif

//-------------------------------------------------------------------
template <class T>
vertex<T>::vertex (const T& r, const T& phi, const T& z, const T& id)
//-------------------------------------------------------------------
{
  _r = r;
  _phi = phi;
  _z = z;
  _hit_id = id;
}
