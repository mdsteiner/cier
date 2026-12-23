#include <cpp11.hpp>

#include <Rmath.h>

#include "kernels.h"
#include "polychoric.h"

using namespace cpp11;

namespace {

cier::Answers as_answers(const integers_matrix<>& responses, const doubles& shift,
                         const doubles& sign) {
  return {INTEGER(responses.data()), responses.nrow(), responses.ncol(), NA_INTEGER,
          REAL(shift.data()), REAL(sign.data())};
}

cier::PerPerson as_per_person(const integers_matrix<>& x) {
  return {INTEGER(x.data()), x.nrow()};
}

}  // namespace

[[cpp11::register]]
list patterns_cpp(integers_matrix<> responses, doubles shift, doubles sign,
                  integers_matrix<> item_at, integers_matrix<> block, int n_blocks) {
  writable::doubles_matrix<> value(responses.nrow() * n_blocks, 4);
  writable::integers_matrix<> status(responses.nrow() * n_blocks, 4);
  cier::score_patterns(as_answers(responses, shift, sign), as_per_person(item_at),
                       as_per_person(block), n_blocks, NA_REAL, REAL(value.data()),
                       INTEGER(status.data()));
  return writable::list({"value"_nm = value, "status"_nm = status});
}

[[cpp11::register]]
list rpr_cpp(integers_matrix<> responses, doubles shift, doubles sign, integers scale,
             int n_scales, integers_matrix<> block, int n_blocks, integers_matrix<> priority) {
  writable::doubles_matrix<> value(responses.nrow() * n_blocks, 1);
  writable::integers_matrix<> status(responses.nrow() * n_blocks, 1);
  cier::score_rpr(as_answers(responses, shift, sign), INTEGER(scale.data()), n_scales,
                  as_per_person(block), n_blocks, INTEGER(priority.data()), priority.ncol(),
                  NA_REAL, REAL(value.data()), INTEGER(status.data()));
  return writable::list({"value"_nm = value, "status"_nm = status});
}

// codes: persons x items, categories numbered from 1 within each item.
[[cpp11::register]]
doubles_matrix<> polychoric_cpp(integers_matrix<> codes, integers n_categories) {
  const int n = codes.nrow(), n_items = codes.ncol();
  const int* values = INTEGER(codes.data());
  const auto item = [&](int j) { return values + static_cast<std::size_t>(j) * n; };
  const int most = *std::max_element(n_categories.begin(), n_categories.end());
  cier::Polychoric pair(most, [](double p) { return Rf_qnorm5(p, 0, 1, 1, 0); });
  writable::doubles_matrix<> out(n_items, n_items);
  for (int i = 0; i < n_items; i++) {
    check_user_interrupt();
    out(i, i) = 1;
    for (int j = i + 1; j < n_items; j++) {
      const double r = pair.estimate(item(i), item(j), n, NA_INTEGER, n_categories[i],
                                     n_categories[j]);
      out(i, j) = r;
      out(j, i) = r;
    }
  }
  return out;
}
