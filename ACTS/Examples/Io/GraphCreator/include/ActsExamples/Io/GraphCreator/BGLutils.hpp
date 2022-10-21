#include <boost/graph/graphml.hpp>  
#include <boost/graph/adjacency_list.hpp>


using namespace boost;

template<typename MutableGraph>
class mutate_graph_impl_yed : public mutate_graph_impl<MutableGraph>
{
public:
mutate_graph_impl_yed(MutableGraph& g, dynamic_properties& dp)
  : mutate_graph_impl<MutableGraph>(g,dp) { }
  
/*  
virtual void
set_vertex_property(const std::string& name, any vertex, const std::string& value, const std::string& value_type)
{
bool type_found = false;
try
  {
mpl::for_each<value_types>(put_property<graph_traits<MutableGraph>::vertex_descriptor, value_types>
(name, m_dp, any_cast<graph_traits<MutableGraph>::vertex_descriptor>(vertex),
   value, value_type, m_type_names, type_found));
}
 catch (bad_lexical_cast)
   {
BOOST_THROW_EXCEPTION(
parse_error("invalid value \"" + value + "\" for key " +
name + " of type " + value_type));
}
}
*/
/*
  virtual void
  set_edge_property(const std::string& name, any edge, const std::string& value, const std::string& value_type)
  {
  bool type_found = false;
  try
  {
  mpl::for_each<value_types>(put_property<graph_traits<MutableGraph>::edge_descriptor, value_types>
  (name, m_dp, any_cast<graph_traits<MutableGraph>::edge_descriptor>(edge),
  value, value_type, m_type_names, type_found));
  }
  catch (bad_lexical_cast)
  {
  BOOST_THROW_EXCEPTION(
  parse_error("invalid value \"" + value + "\" for key " +
  name + " of type " + value_type));
  }
  }
*/
};
