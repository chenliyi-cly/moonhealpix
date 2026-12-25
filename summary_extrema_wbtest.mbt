///|
test "map extrema are values, not the first and last populated pixels" {
  let g = Grid::new(2)
  let m = ScalarMap::filled(g, Nested, None, g.npix())
  for
    data in [
      [3.0, -7.0, 11.0, 2.0],
      [2.0, 11.0, -7.0, 3.0],
      [11.0, 3.0, 2.0, -7.0],
    ] {
    let mut values = m
    for j, x in data {
      values = values.with_value(2 + j * 9, Some(x))
    }
    for map in [values, values.reorder(Ring)] {
      let s = map.summary().unwrap()
      assert_eq(s.minimum(), -7.0)
      assert_eq(s.maximum(), 11.0)
      assert_eq(s.count(), 4)
      assert_eq(s.missing(), 44)
      assert_eq(s.sum(), 9.0)
    }
  }
  assert_eq(m.summary(), None)
}

///|
test "extrema retain the sign of one-sided data after masking and coalescing" {
  let g = Grid::new(1)
  for sign in [-1.0, 1.0] {
    let m = ScalarMap::filled(g, Nested, Some(5.0 * sign), 12)
      .with_value(3, Some(2.0 * sign))
      .with_value(7, Some(8.0 * sign))
    let set = PixelSet::new(g, Nested, [PixelRange::new(g, 2, 6)])
    let selected = m.masked(set)
    let s = selected.summary().unwrap()
    assert_eq(s.minimum(), if sign < 0.0 { -5.0 } else { 2.0 })
    assert_eq(s.maximum(), if sign < 0.0 { -2.0 } else { 5.0 })
    let all = selected.coalesce(m).summary().unwrap()
    assert_eq(all.minimum(), if sign < 0.0 { -8.0 } else { 2.0 })
    assert_eq(all.maximum(), if sign < 0.0 { -2.0 } else { 8.0 })
  }
}
