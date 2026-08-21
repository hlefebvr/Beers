/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "util/stringutil.h"

#include <algorithm>  // for std::transform
#include <cassert>
#include <cctype>

/*
void strRemoveWhitespace(char* str) {
  char* dest = str;
  do
    while (isspace(*str)) str++;
  while ((*dest++ = *str++));
}

char* strClone(const char* str) {
  size_t n;
  n = strlen(str);

  char* cpy = new char[n + 1];
  strcpy(cpy, str);
  return cpy;
}

int strIsWhitespace(const char* str) {
  while (*str != '\0') {
    if (!isspace((unsigned char)*str)) {
      return 0;
    }
    str++;
  }
  return 1;
}

void strToLower(char* str) {
  int i;
  for (i = 0; str[i] != '\0'; i++) {
    str[i] = (char)tolower(str[i]);
  }
}

void strTrim(char* str) {
  int i;
  int begin = 0;
  int end = strlen(str) - 1;

  while (isspace((unsigned char)str[begin])) begin++;

  while ((end >= begin) && isspace((unsigned char)str[end])) end--;

  // Shift all characters back to the start of the string array.
  for (i = begin; i <= end; i++) str[i - begin] = str[i];

  str[i - begin] = '\0';  // Null terminate string.
}
*/

// std::string& str_tolower(std::string str) {
//   std::transform(str.begin(), str.end(), str.begin(),
//                  [](unsigned char c) { return std::tolower(c); }  // correct
//   );
//   return str;
// }

void tolower(std::string& str) {
  std::transform(str.begin(), str.end(), str.begin(),
                 [](unsigned char c) { return std::tolower(c); });
}

void toupper(std::string& str) {
  std::transform(str.begin(), str.end(), str.begin(),
                 [](unsigned char c) { return std::toupper(c); });
}

namespace {

// Membership table for a set of characters, so that testing whether a
// character belongs to the set is a single array lookup.
//
// The std::string::find_first_of and find_first_not_of overloads that
// take a set of characters are implemented by scanning that set for
// every character that is looked at, so scanning a string of length n
// for a set of size m costs O(n*m) rather than O(n). Since every line
// of an MPS file is scanned for the same six-character set of
// whitespace, this is worth avoiding.
class CharacterSet {
 public:
  explicit CharacterSet(const std::string& chars) {
    for (char c : chars) in_set_[static_cast<unsigned char>(c)] = true;
  }

  bool contains(char c) const { return in_set_[static_cast<unsigned char>(c)]; }

  // Position of the first character at or after pos that is not in the
  // set, or std::string::npos if there is no such character
  size_t findFirstNotOf(const std::string& str, size_t pos) const {
    for (size_t size = str.size(); pos < size; pos++)
      if (!contains(str[pos])) return pos;
    return std::string::npos;
  }

  // Position of the first character at or after pos that is in the
  // set, or std::string::npos if there is no such character
  size_t findFirstOf(const std::string& str, size_t pos) const {
    for (size_t size = str.size(); pos < size; pos++)
      if (contains(str[pos])) return pos;
    return std::string::npos;
  }

  // Position just after the last character that is not in the set, so
  // zero if every character of str is in the set
  size_t findEndNotOf(const std::string& str) const {
    size_t pos = str.size();
    while (pos > 0 && contains(str[pos - 1])) pos--;
    return pos;
  }

 private:
  bool in_set_[256] = {};
};

// Table for the default set of characters
const CharacterSet& defaultCharacterSet() {
  static const CharacterSet character_set(default_non_chars);
  return character_set;
}

// Whether chars is the default set of characters, in which case the
// table above applies. Since callers almost always accept the default
// argument, the address comparison usually succeeds and no characters
// are compared
bool isDefaultCharacterSet(const std::string& chars) {
  return &chars == &default_non_chars || chars == default_non_chars;
}

// Position of the first character of the first word in str at or after
// start, and of the first character after that word, where words are
// separated by the default set of characters. Both are set to the
// length of str if there is no such word
void firstWordSpan(const std::string& str, size_t start, size_t& word_start,
                   size_t& word_end) {
  const CharacterSet& character_set = defaultCharacterSet();
  word_start = character_set.findFirstNotOf(str, start);
  if (word_start == std::string::npos) {
    word_start = str.size();
    word_end = str.size();
    return;
  }
  word_end = character_set.findFirstOf(str, word_start);
  if (word_end == std::string::npos) word_end = str.size();
}

}  // namespace

std::string& ltrim(std::string& str, const std::string& chars) {
  if (isDefaultCharacterSet(chars)) {
    str.erase(0, defaultCharacterSet().findFirstNotOf(str, 0));
    return str;
  }
  str.erase(0, str.find_first_not_of(chars));
  return str;
}

std::string& rtrim(std::string& str, const std::string& chars) {
  if (isDefaultCharacterSet(chars)) {
    str.erase(defaultCharacterSet().findEndNotOf(str));
    return str;
  }
  str.erase(str.find_last_not_of(chars) + 1);
  return str;
}

std::string& trim(std::string& str, const std::string& chars) {
  return ltrim(rtrim(str, chars), chars);
}

bool is_empty(char c, const std::string& chars) {
  if (isDefaultCharacterSet(chars)) return defaultCharacterSet().contains(c);
  size_t pos = chars.find_first_of(c);
  if (pos == std::string::npos || pos == chars.size()) return false;
  return true;
}

bool is_empty(std::string& str, const std::string& chars) {
  size_t pos = isDefaultCharacterSet(chars)
                   ? defaultCharacterSet().findFirstNotOf(str, 0)
                   : str.find_first_not_of(chars);
  if (pos == std::string::npos || pos == str.size()) return true;
  return false;
}

bool is_end(std::string& str, size_t end, const std::string& chars) {
  size_t pos = isDefaultCharacterSet(chars)
                   ? defaultCharacterSet().findFirstNotOf(str, end)
                   : str.find_first_not_of(chars, end);
  if (pos == std::string::npos || pos == str.size()) return true;
  return false;
}

size_t first_word_end(std::string& str, size_t start) {
  size_t word_start;
  size_t word_end;
  firstWordSpan(str, start, word_start, word_end);
  return word_end;
}

std::string first_word(std::string& str, size_t start) {
  size_t word_end;
  return first_word(str, start, word_end);
}

std::string first_word(std::string& str, size_t start, size_t& word_end) {
  // If there is no word at or after start, both ends of the span are
  // the length of str, so the empty string is returned
  size_t word_start;
  firstWordSpan(str, start, word_start, word_end);
  return str.substr(word_start, word_end - word_start);
}
