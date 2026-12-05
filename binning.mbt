///|
/// Weighted observations aggregated on the catalogue's NESTED grid.
pub struct BinnedStats {
  counts : ScalarMap
  weights : ScalarMap
  sums : ScalarMap
  means : ScalarMap
  variances : ScalarMap
}

///|
pub fn BinnedStats::counts(self : BinnedStats) -> ScalarMap {
  self.counts
}

///|
pub fn BinnedStats::weights(self : BinnedStats) -> ScalarMap {
  self.weights
}

///|
pub fn BinnedStats::sums(self : BinnedStats) -> ScalarMap {
  self.sums
}

///|
pub fn BinnedStats::means(self : BinnedStats) -> ScalarMap {
  self.means
}

///|
pub fn BinnedStats::variances(self : BinnedStats) -> ScalarMap {
  self.variances
}

///|
/// Nonnegative finite weights; zero weight and missing values are ignored.
/// Count and weight maps are defined everywhere (zero in empty bins).
/// Sum, mean and population variance are missing where no observation remains.
/// Reductions use canonical (value, weight) order and centered two-pass moments.
/// Reordering the same observation multiset does not change numeric outputs.
/// All numeric intermediates must be finite; overflow raises InvalidData.
/// A positive weight that underflows when scaled by the largest weight also
/// raises InvalidData instead of being silently discarded.
pub fn Catalog::bin_values(
  self : Catalog,
  values : Array[Double?],
  weights : Array[Double],
  max_pixels : Int32,
) -> BinnedStats raise HealpixError {
  let grid = self.grid
  if max_pixels < 0 || grid.npix > max_pixels {
    raise ResourceLimit
  }
  if values.length() != self.sources.length() ||
    weights.length() != values.length() {
    raise InvalidData
  }
  for i = 0; i < values.length(); i = i + 1 {
    if !finite(weights[i]) || weights[i] < 0.0 {
      raise InvalidData
    }
    if values[i] is Some(v) {
      if !finite(v) {
        raise InvalidData
      }
    }
  }
  let counts : Array[Double?] = Array::make(grid.npix, Some(0.0))
  let total_weights : Array[Double?] = Array::make(grid.npix, Some(0.0))
  let sums : Array[Double?] = Array::make(grid.npix, None)
  let means : Array[Double?] = Array::make(grid.npix, None)
  let variances : Array[Double?] = Array::make(grid.npix, None)
  for bin in self.bins {
    let observations : Array[(Double, Double)] = []
    for j = bin.start; j < bin.end; j = j + 1 {
      let i = self.indices[j].1
      if values[i] is Some(v) && weights[i] > 0.0 {
        observations.push((v, weights[i]))
      }
    }
    if !observations.is_empty() {
      let stats = stable_moments(observations)
      let p = bin.pixel
      counts[p] = Some(observations.length().to_double())
      total_weights[p] = Some(stats.weight)
      sums[p] = Some(stats.sum)
      means[p] = Some(stats.mean)
      variances[p] = Some(stats.variance)
    }
  }
  {
    counts: { grid, ordering: Nested, data: counts, },
    weights: { grid, ordering: Nested, data: total_weights, },
    sums: { grid, ordering: Nested, data: sums, },
    means: { grid, ordering: Nested, data: means, },
    variances: { grid, ordering: Nested, data: variances, },
  }
}
