#include <cpp11.hpp>

#include "kernels.h"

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
