#include "string_utils.hpp"

#include <regex>
#include <vector>

std::string extract_event_id_from_filename(const std::string& filename){
  std::regex numberRegex(R"(\d+)");
  std::sregex_iterator it(filename.begin(), filename.end(), numberRegex);
  std::sregex_iterator end;
  std::vector<std::string> numbers;

  while(it!=end){
    numbers.push_back(it->str());
    ++it;
  }

  if(numbers.size()>0)
    return numbers.back();
  else
    return "";
}