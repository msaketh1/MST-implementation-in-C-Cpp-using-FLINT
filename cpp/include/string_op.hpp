#pragma once
#include <algorithm>
#include <string>
#include <vector>

// Split s at every c, dropping empty fields
inline std::vector<std::string> string_split(char c, const std::string& s) {
  std::vector<std::string> ret;
  auto pit=s.begin();
  while(true) {
    auto it=std::find(pit,s.end(),c);
    if(it!=pit) ret.emplace_back(pit,it);
    if(it==s.end()) break;
    pit=it+1;
  }
  return ret;
}
