/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_JsonChecksImplem.H
 * @brief  Implementation of CD_JsonChecks.H
 * @author Robert Marskar
 */

#ifndef CD_JSONCHECKSIMPLEM_H
#define CD_JSONCHECKSIMPLEM_H

// Std includes
#include <algorithm>
#include <limits>
#include <sstream>
#include <type_traits>

// Chombo includes
#include <MayDay.H>
#include <REAL.H>

// Our includes
#include <CD_JsonChecks.H>
#include <CD_NamespaceHeader.H>

namespace JsonChecks {

template <typename J>
std::vector<std::string>
unknownKeys(const J& a_object, const std::set<std::string>& a_allowed, const std::string& a_context)
{
  std::vector<std::string> messages;

  if (!(a_object.is_object())) {
    return messages;
  }

  // Edit distance between two keys.
  auto editDistance = [](const std::string& a, const std::string& b) -> size_t {
    std::vector<size_t> prev(b.size() + 1);
    std::vector<size_t> cur(b.size() + 1);

    for (size_t j = 0; j <= b.size(); j++) {
      prev[j] = j;
    }

    for (size_t i = 1; i <= a.size(); i++) {
      cur[0] = i;

      for (size_t j = 1; j <= b.size(); j++) {
        const size_t substitution = prev[j - 1] + ((a[i - 1] == b[j - 1]) ? 0 : 1);

        cur[j] = std::min({prev[j] + 1, cur[j - 1] + 1, substitution});
      }

      std::swap(prev, cur);
    }

    return prev[b.size()];
  };

  // The words of a key in sorted order, so that e.g. 'E/N scale' and 'scale E/N' compare equal.
  auto sortedWords = [](const std::string& a_key) -> std::vector<std::string> {
    std::stringstream        ss(a_key);
    std::string              word;
    std::vector<std::string> words;

    while (ss >> word) {
      words.push_back(word);
    }

    std::sort(words.begin(), words.end());

    return words;
  };

  for (const auto& entry : a_object.items()) {
    const std::string& key = entry.key();

    if (a_allowed.count(key) == 0) {
      std::string suggestion;
      size_t      bestDistance = std::numeric_limits<size_t>::max();

      for (const auto& allowed : a_allowed) {
        const size_t distance = editDistance(key, allowed);

        const bool sameWords = sortedWords(key) == sortedWords(allowed);
        const bool contained = allowed.find(key) != std::string::npos || key.find(allowed) != std::string::npos;
        const bool closeEdit = distance <= 2;

        if ((sameWords || contained || closeEdit) && distance < bestDistance) {
          bestDistance = distance;
          suggestion   = allowed;
        }
      }

      std::string message = "unknown key '" + key + "' in '" + a_context + "'.";

      if (!(suggestion.empty())) {
        message += " Did you mean '" + suggestion + "'?";
      }

      message += " Allowed keys are:";

      for (const auto& allowed : a_allowed) {
        message += " '" + allowed + "'";
      }

      messages.push_back(message);
    }
  }

  return messages;
}

template <typename T, typename J>
T
get(const J& a_value, const std::string& a_context)
{
  bool        valid = false;
  std::string expected;

  if constexpr (std::is_same_v<T, bool>) {
    valid    = a_value.is_boolean();
    expected = "true or false";
  }
  else if constexpr (std::is_same_v<T, int> || std::is_same_v<T, long long>) {
    valid    = a_value.is_number_integer();
    expected = "an integer";
  }
  else if constexpr (std::is_same_v<T, Real>) {
    valid    = a_value.is_number();
    expected = "a number";
  }
  else if constexpr (std::is_same_v<T, std::string>) {
    valid    = a_value.is_string();
    expected = "a string";
  }
  else if constexpr (std::is_same_v<T, std::vector<std::string>>) {
    valid    = a_value.is_array() && std::all_of(a_value.begin(), a_value.end(), [](const J& a_element) {
              return a_element.is_string();
            });
    expected = "a list of strings";
  }
  else {
    static_assert(std::is_same_v<T, bool>, "JsonChecks::get - unsupported type");
  }

  if (!valid) {
    const std::string error = "'" + a_context + "' must be " + expected + ", but is " + a_value.dump();

    MayDay::Error(error.c_str());
  }

  if constexpr (std::is_same_v<T, int>) {
    const long long v = a_value.template get<long long>();

    if (v < std::numeric_limits<int>::min() || v > std::numeric_limits<int>::max()) {
      const std::string error = "'" + a_context + "' is out of range: " + a_value.dump();

      MayDay::Error(error.c_str());
    }
  }

  return a_value.template get<T>();
}

template <typename T, typename J>
T
value(const J& a_object, const std::string& a_key, const T& a_default, const std::string& a_context)
{
  if (a_object.is_object() && a_object.contains(a_key)) {
    return JsonChecks::get<T>(a_object[a_key], a_context + "/" + a_key);
  }

  return a_default;
}
} // namespace JsonChecks

#include <CD_NamespaceFooter.H>

#endif
