///|
test "regression bin population variance is independent of observation permutations" {
  let p = LonLat::degrees(10.0, 0.0)
  let c = Catalog::new(Grid::new(1), [p, p, p], 3)
  let x = 10000000000000000.0
  for
    values in [
      [Some(x), Some(x + 2.0), Some(x + 4.0)],
      [Some(x), Some(x + 4.0), Some(x + 2.0)],
      [Some(x + 2.0), Some(x), Some(x + 4.0)],
      [Some(x + 2.0), Some(x + 4.0), Some(x)],
      [Some(x + 4.0), Some(x), Some(x + 2.0)],
      [Some(x + 4.0), Some(x + 2.0), Some(x)],
    ] {
    let s = c.bin_values(values, [1.0, 1.0, 1.0], 12)
    assert_eq(s.variances().get(c.grid().lonlat_to_nested(p)), Some(8.0 / 3.0))
  }
}

///|
test "regression map summary uses centered variance for large offsets" {
  let data : Array[Double?] = Array::make(12, None)
  data[0] = Some(10000000000000000.0)
  data[1] = Some(10000000000000002.0)
  data[2] = Some(10000000000000004.0)
  let s = ScalarMap::new(Grid::new(1), Nested, data, 12).summary().unwrap()
  assert_eq(s.variance(), 8.0 / 3.0)
}

///|
test "regression summary and resampling preserve a residual after cancellation" {
  let data : Array[Double?] = Array::make(48, None)
  data[0] = Some(10000000000000000.0)
  data[1] = Some(1.0)
  data[2] = Some(-10000000000000000.0)
  let m = ScalarMap::new(Grid::new(2), Nested, data, 48)
  assert_eq(m.summary().unwrap().sum(), 1.0)
  for input in [m, m.reorder(Ring)] {
    let down = input.resample(Grid::new(1), Sum, 12).reorder(Nested)
    assert_eq(down.get(0), Some(1.0))
    assert_eq(
      input.resample(Grid::new(1), Mean, 12).reorder(Nested).get(0),
      Some(1.0 / 3.0),
    )
  }
}

///|
fn statistics_close(actual : Double, expected : Double) -> Unit raise {
  let tolerance = expected.abs() * 2.0e-13 + 4.0e-323
  assert_true(finite(actual))
  assert_true((actual - expected).abs() <= tolerance)
}

///|
fn statistics_check_oracle(
  values : Array[Double],
  weights : Array[Double],
  expected : Array[Double],
  expected_summary : Array[Double],
  permutations : Array[Array[Int32]],
) -> Unit raise {
  let point = LonLat::degrees(10.0, 0.0)
  let g = Grid::new(1)
  let catalog = Catalog::new(
    g,
    Array::make(values.length(), point),
    values.length(),
  )
  let pixel = g.lonlat_to_nested(point)
  let baseline = catalog.bin_values(values.map(v => Some(v)), weights, 12)
  for permutation in permutations {
    let v = permutation.map(i => Some(values[i]))
    let w = permutation.map(i => weights[i])
    let result = catalog.bin_values(v, w, 12)
    let outputs = [
      result.weights().get(pixel).unwrap(),
      result.sums().get(pixel).unwrap(),
      result.means().get(pixel).unwrap(),
      result.variances().get(pixel).unwrap(),
    ]
    for i = 0; i < outputs.length(); i = i + 1 {
      statistics_close(outputs[i], expected[i])
    }
    // All numeric fields, not only variance, are exactly permutation invariant.
    assert_eq(result.counts().values(), baseline.counts().values())
    assert_eq(result.weights().values(), baseline.weights().values())
    assert_eq(result.sums().values(), baseline.sums().values())
    assert_eq(result.means().values(), baseline.means().values())
    assert_eq(result.variances().values(), baseline.variances().values())
    let map_data : Array[Double?] = Array::make(12, None)
    for i = 0; i < v.length(); i = i + 1 {
      map_data[i] = v[i]
    }
    let map = ScalarMap::new(g, Nested, map_data, 12)
    assert_eq(map.summary(), map.reorder(Ring).summary())
    let summary = map.summary().unwrap()
    statistics_close(summary.sum(), expected_summary[1])
    statistics_close(summary.mean(), expected_summary[2])
    statistics_close(summary.variance(), expected_summary[3])
    let unweighted = catalog.bin_values(
      v,
      Array::make(values.length(), 1.0),
      12,
    )
    assert_eq(
      map.summary().unwrap().variance(),
      unweighted.variances().get(pixel).unwrap(),
    )
    assert_eq(
      map.summary().unwrap().mean(),
      unweighted.means().get(pixel).unwrap(),
    )
    assert_eq(
      map.summary().unwrap().sum(),
      unweighted.sums().get(pixel).unwrap(),
    )
  }
}

///|
test "statistics reject unrepresentable moments without mutating input" {
  let point = LonLat::degrees(0.0, 0.0)
  let catalog = Catalog::new(Grid::new(1), [point, point], 2)
  let values = [Some(1.0), Some(2.0)]
  // A positive weight must never silently underflow into an ignored zero.
  acceptance_expect_error(
    () => catalog.bin_values(values, [5.0e-324, 1.0e308], 12) |> ignore,
    InvalidData,
  )
  assert_eq(values, [Some(1.0), Some(2.0)])
  acceptance_expect_error(
    () => {
      catalog.bin_values([Some(1.0e308), Some(1.0e308)], [1.0, 1.0], 12)
      |> ignore
    },
    InvalidData,
  )
  assert_eq(
    catalog
    .bin_values(values, [1.0, 1.0], 12)
    .means()
    .get(catalog.grid().lonlat_to_nested(point)),
    Some(1.5),
  )
}

///|
test "statistics zero weights missing values and constant bins remain explicit" {
  let point = LonLat::degrees(0.0, 0.0)
  let c = Catalog::new(Grid::new(1), [point, point, point], 3)
  let pixel = c.grid().lonlat_to_nested(point)
  for order in [[0, 1, 2], [2, 0, 1], [1, 2, 0]] {
    let values = [Some(1.0e16), None, Some(-1.0e16)]
    let weights = [1.0, 2.0, 0.0]
    let s = c.bin_values(
      order.map(i => values[i]),
      order.map(i => weights[i]),
      12,
    )
    assert_eq(s.counts().get(pixel), Some(1.0))
    assert_eq(s.means().get(pixel), Some(1.0e16))
    assert_eq(s.variances().get(pixel), Some(0.0))
  }
  let empty = c.bin_values([None, Some(1.0), None], [1.0, 0.0, 1.0], 12)
  assert_eq(empty.weights().get(pixel), Some(0.0))
  assert_eq(empty.counts().get(pixel), Some(0.0))
  assert_eq(empty.variances().get(pixel), None)
}

///|
test "statistics separate pixel accumulators and ordering without aliasing" {
  let grid = Grid::new(2)
  let data : Array[Double?] = Array::make(48, None)
  data[0] = Some(10000000000000000.0)
  data[1] = Some(1.0)
  data[2] = Some(-10000000000000000.0)
  data[4] = Some(4.0)
  data[5] = Some(8.0)
  let map = ScalarMap::new(grid, Nested, data, 48)
  for input in [map, map.reorder(Ring)] {
    let sum = input.resample(Grid::new(1), Sum, 12).reorder(Nested)
    let mean = input.resample(Grid::new(1), Mean, 12).reorder(Nested)
    assert_eq(sum.get(0), Some(1.0))
    assert_eq(sum.get(1), Some(12.0))
    assert_eq(sum.get(2), None)
    assert_eq(mean.get(0), Some(1.0 / 3.0))
    assert_eq(mean.get(1), Some(6.0))
    assert_eq(input.reorder(Nested).values(), map.values())
  }
  assert_eq(data[1], Some(1.0))
}
