# Unit test for .betaFromMethUnmeth(). Unlike the other utils helpers
# (test-pure-utils.R), this one calls DelayedArray::pmax2 / pmin2, which
# resolve through minfi's namespace imports -- so it belongs in the unit
# tier (minfi loaded) rather than the pure tier, keeping the pure runner
# free of a DelayedArray attach.

test_that(".betaFromMethUnmeth computes betas with clipping and guards", {
    expect_equal(.betaFromMethUnmeth(c(10, 0), c(0, 10), object = NULL),
                 c(1, 0))
    # betaThreshold clamps into [thr, 1 - thr].
    expect_equal(
        .betaFromMethUnmeth(c(10, 0), c(0, 10), object = NULL,
                            betaThreshold = 0.1),
        c(0.9, 0.1))
    # offset widens the denominator.
    expect_equal(.betaFromMethUnmeth(10, 10, object = NULL, offset = 100),
                 10 / 120)
    expect_error(.betaFromMethUnmeth(1, 1, NULL, offset = -1))
    expect_error(.betaFromMethUnmeth(1, 1, NULL, betaThreshold = 0.6))
})
