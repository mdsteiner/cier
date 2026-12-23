// Index kernels in plain C++: they know neither R nor the binding library.
//
// Matrices are column-major with one row per person. Items, blocks and scales are numbered
// from 1. A block is a set of items that is scored on its own: the whole questionnaire, a
// scale, or a third of the presented sequence.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace cier {

enum Status { scored = 0, too_few = 1, no_variance = 2 };

// One row per person, or a single row that holds for everybody.
struct PerPerson {
  const int* values;
  int nrow;
  bool shared() const { return nrow == 1; }
  int at(int person, int column) const {
    return values[(shared() ? 0 : person) + static_cast<std::size_t>(column) * nrow];
  }
};

struct Answers {
  const int* values;
  int persons;
  int items;
  int missing;          // code of a missing answer
  const double* shift;  // reverse-scored answer = shift + sign * answer
  const double* sign;
  int at(int person, int item) const {
    return values[person + static_cast<std::size_t>(item) * persons];
  }
  double keyed(int answer, int item) const { return shift[item] + sign[item] * answer; }
};

// Pearson correlation; false if one side is constant. No tolerance is needed: the values are
// quotients of whole numbers, and equal quotients are equal as doubles. Taking all values
// relative to the first keeps the sums accurate in one pass.
inline bool correlate(const double* a, const double* b, int n, double& r) {
  double sa = 0, sb = 0, saa = 0, sbb = 0, sab = 0;
  for (int k = 1; k < n; k++) {
    const double da = a[k] - a[0], db = b[k] - b[0];
    sa += da;
    sb += db;
    saa += da * da;
    sbb += db * db;
    sab += da * db;
  }
  if (saa == 0 || sbb == 0) return false;
  r = (sab - sa * sb / n) / std::sqrt((saa - sa * sa / n) * (sbb - sb * sb / n));
  r = std::max(-1.0, std::min(1.0, r));
  return true;
}

// LongString, IRV, Laz.R and person-total correlation.
// item_at: the item at each position. block: the block of each item.
// value, status: (persons x blocks) rows, persons fastest, and one column per index.
inline void score_patterns(const Answers& x, const PerPerson& item_at, const PerPerson& block,
                           int n_blocks, double na, double* value, int* status) {
  const int J = x.items;
  const std::size_t units = static_cast<std::size_t>(x.persons) * n_blocks;

  std::vector<double> total(J, 0.0);
  std::vector<int> answered(J, 0);
  for (int j = 0; j < J; j++) {
    for (int i = 0; i < x.persons; i++) {
      const int answer = x.at(i, j);
      if (answer == x.missing) continue;
      total[j] += x.keyed(answer, j);
      answered[j]++;
    }
  }

  std::vector<int> members(static_cast<std::size_t>(J) * n_blocks), size(n_blocks);
  std::vector<int> distinct(J), moves(static_cast<std::size_t>(J) * J, 0);
  std::vector<double> own(J), others(J);

  for (int i = 0; i < x.persons; i++) {
    if (i == 0 || !item_at.shared() || !block.shared()) {
      std::fill(size.begin(), size.end(), 0);
      for (int t = 0; t < J; t++) {
        const int item = item_at.at(i, t) - 1, b = block.at(i, item) - 1;
        members[static_cast<std::size_t>(b) * J + size[b]++] = item;
      }
    }
    for (int b = 0; b < n_blocks; b++) {
      const int* item = members.data() + static_cast<std::size_t>(b) * J;
      int answers = 0, run = 0, longest = 0, pairs = 0, n_distinct = 0, n_moves = 0;
      int previous = -1;  // code of the preceding answer, -1 after a gap
      double sum = 0, squares = 0, reference = 0;  // of the answers relative to the first
      for (int t = 0; t < size[b]; t++) {
        const int j = item[t], answer = x.at(i, j);
        if (answer == x.missing) {
          previous = -1;
          continue;
        }
        // Codes in order of appearance keep the table of moves small for any answer scale. The
        // search always runs to the end, as leaving early is slower (unpredictable branch).
        int code = n_distinct;
        for (int k = 0; k < n_distinct; k++) code = distinct[k] == answer ? k : code;
        if (code == n_distinct) distinct[n_distinct++] = answer;
        run = code == previous ? run + 1 : 1;
        longest = std::max(longest, run);
        if (previous >= 0) {
          moves[static_cast<std::size_t>(previous) * J + code]++;
          n_moves++;
        }
        previous = code;
        if (answers++ == 0) reference = answer;
        sum += answer - reference;
        squares += (answer - reference) * (answer - reference);
        if (answered[j] > 1) {
          own[pairs] = x.keyed(answer, j);
          others[pairs] = (total[j] - own[pairs]) / (answered[j] - 1);
          pairs++;
        }
      }

      const std::size_t unit = i + static_cast<std::size_t>(b) * x.persons;
      const auto store = [&](int index, Status s, double v) {
        value[unit + units * index] = s == scored ? v : na;
        status[unit + units * index] = s;
      };

      store(0, answers < 2 ? too_few : scored, longest);

      store(1, answers < 2 ? too_few : scored,
            std::sqrt((squares - sum * sum / answers) / (answers - 1)));

      // Sum over answers a, b of n_ab * P(b | a), divided by the number of moves.
      double predicted = 0;
      for (int from = 0; from < n_distinct; from++) {
        double n_from = 0, sum_squares = 0;
        for (int to = 0; to < n_distinct; to++) {
          int& n = moves[static_cast<std::size_t>(from) * J + to];
          n_from += n;
          sum_squares += static_cast<double>(n) * n;
          n = 0;
        }
        if (n_from > 0) predicted += sum_squares / n_from;
      }
      store(2, n_moves < 2 ? too_few : scored, predicted / n_moves);

      double r = 0;
      const Status s = pairs < 3 ? too_few
                       : correlate(own.data(), others.data(), pairs, r) ? scored : no_variance;
      store(3, s, r);
    }
  }
}

// Resampled personal reliability: mean over random splits of the Spearman-Brown corrected
// correlation, across scales, of the means of two halves of each scale.
// priority: items x splits, each column a random order of the items. The items of a scale (in a
// block) that come first in it form the first half, so that one draw serves everybody even
// if the blocks differ between persons.
inline void score_rpr(const Answers& x, const int* scale, int n_scales, const PerPerson& block,
                      int n_blocks, const int* priority, int n_splits, double na, double* value,
                      int* status) {
  const int J = x.items, cells = n_scales * n_blocks;
  std::vector<int> cell(J), size(cells), seen(cells), n(2 * cells), usable(n_blocks);
  std::vector<int> half(static_cast<std::size_t>(J) * n_splits);
  std::vector<double> sum(2 * cells), first(n_scales), second(n_scales), total(n_blocks);
  std::vector<int> splits(n_blocks);

  for (int i = 0; i < x.persons; i++) {
    if (i == 0 || !block.shared()) {
      std::fill(size.begin(), size.end(), 0);
      for (int j = 0; j < J; j++) {
        cell[j] = (block.at(i, j) - 1) * n_scales + scale[j] - 1;
        size[cell[j]]++;
      }
      for (int s = 0; s < n_splits; s++) {
        const std::size_t column = static_cast<std::size_t>(s) * J;
        std::fill(seen.begin(), seen.end(), 0);
        for (int k = 0; k < J; k++) {
          const int j = priority[column + k] - 1;
          half[column + j] = seen[cell[j]]++ < (size[cell[j]] + 1) / 2 ? 0 : 1;
        }
      }
    }
    std::fill(total.begin(), total.end(), 0.0);
    std::fill(splits.begin(), splits.end(), 0);
    std::fill(usable.begin(), usable.end(), 0);
    for (int s = 0; s < n_splits; s++) {
      const int* in_half = half.data() + static_cast<std::size_t>(s) * J;
      std::fill(sum.begin(), sum.end(), 0.0);
      std::fill(n.begin(), n.end(), 0);
      for (int j = 0; j < J; j++) {
        const int answer = x.at(i, j);
        if (answer == x.missing) continue;
        const int c = 2 * cell[j] + in_half[j];
        sum[c] += x.keyed(answer, j);
        n[c]++;
      }
      for (int b = 0; b < n_blocks; b++) {
        int scales = 0;
        for (int c = 2 * b * n_scales; c < 2 * (b + 1) * n_scales; c += 2) {
          if (n[c] == 0 || n[c + 1] == 0) continue;
          first[scales] = sum[c] / n[c];
          second[scales] = sum[c + 1] / n[c + 1];
          scales++;
        }
        if (scales < 3) continue;  // with two scales, always 1 or -1
        usable[b]++;
        double r;
        if (!correlate(first.data(), second.data(), scales, r)) continue;
        total[b] += r > -1 ? std::max(-1.0, 2 * r / (1 + r)) : -1.0;
        splits[b]++;
      }
    }
    for (int b = 0; b < n_blocks; b++) {
      const std::size_t unit = i + static_cast<std::size_t>(b) * x.persons;
      value[unit] = splits[b] > 0 ? total[b] / splits[b] : na;
      status[unit] = splits[b] > 0 ? scored : usable[b] > 0 ? no_variance : too_few;
    }
  }
}

}  // namespace cier
