# uorf_counts = "realistic" (2026-12-09): every preset simulates the realistic genome, so presets differ only in noise.

test_that("uorf_counts = 'realistic' gives every preset the realistic genome and changes nothing else", {
  real <- simulation_preset("realistic")$genome
  for (n in c("clean", "noisy", "realistic", "realistic_heterogeneous_multistudy")) {
    on <- simulation_preset(n, uorf_counts = "realistic"); def <- simulation_preset(n)
    expect_identical(on$genome, real, label = n)
    expect_identical(deparse(on[setdiff(names(on), "genome")]), deparse(def[setdiff(names(def), "genome")]))
  }
  # default keeps the preset's own counts
  expect_identical(simulation_preset("clean")$genome$max_uorfs, 1)
  expect_equal(simulation_preset("noisy")$genome$uorf_count_probs, human_uorf_count_probs()^0.7)
  expect_error(simulation_preset("noisy", uorf_counts = "bogus"))
})
