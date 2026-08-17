# The inverse of the presented matrix: read each item's value back out of the slot it was
# shown in. Production needs only the forward direction, so the trip home lives here --
# but it goes through order_presented() rather than the scatter behind it, because the
# accessor is where "the order was never recorded" becomes a refusal instead of the
# stored column order.
#
# A cell whose position was never recorded comes back NA, which is the whole point: the
# trip is an identity only under complete coverage, and an implementation that closed the
# gaps would score runs no respondent was shown.

#
# `position` is the mask the RETURN leg reads, and it defaults to the one the outward leg
# used. Overriding it is how a test models the two legs disagreeing, which is the failure
# a round trip can see -- a mask flipped in BOTH legs composes back to an identity and is
# caught by the slot-by-slot oracle instead.
order_gathered <- function(responses, order, position = order$position) {
  presented <- order_presented(responses, order)
  at <- cbind(rep(seq_len(nrow(position)), ncol(position)), as.vector(position))
  matrix(presented[at], nrow(position), ncol(position), dimnames = dimnames(responses))
}
