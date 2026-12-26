///|
test "wrapped boxes match exhaustive center membership" {
  let g = Grid::new(8)
  for
    region in [
      LonLatBox::degrees(350.0, 30.0, -30.0, 60.0),
      LonLatBox::degrees(0.0, 360.0, -90.0, 90.0),
      LonLatBox::degrees(0.0, 0.0, -90.0, 90.0),
    ] {
    let selection = g.query_box(region, 1000, 10000)
    for p = 0; p < g.npix(); p = p + 1 {
      assert_eq(selection.contains(p), region.contains(g.ring_center(p)))
    }
  }
  let half = LonLatBox::degrees(0.0, 180.0, -90.0, 90.0)
  assert_true(half.contains(LonLat::degrees(0.0, 0.0)))
  assert_true(!half.contains(LonLat::degrees(180.0, 0.0)))
  assert_true(
    try {
      LonLatBox::degrees(0.0, 361.0, -90.0, 90.0) |> ignore
      false
    } catch {
      _ => true
    },
  )
}

///|
test "the 30 degree latitude limits include both exact boundary rings at every level" {
  for level in 2..<14 {
    let g = Grid::from_level(level)
    let n = g.nside()
    // z=2*(2*n-r)/(3*n): r runs from 5*n/4 through 11*n/4 inclusive.
    let count = (3 * n / 2 + 1) * 4 * n
    let full = LonLatBox::degrees(0.0, 360.0, -30.0, 30.0)
    let chosen = g.query_box(full, g.npix(), 4 * n)
    assert_eq(chosen.count(), count)
    let inner = (30.0.reinterpret_as_int64() - 1L).reinterpret_as_double()
    let narrow = LonLatBox::degrees(0.0, 360.0, -inner, inner)
    assert_eq(g.query_box(narrow, g.npix(), 4 * n).count(), count - 8 * n)
    for (r, lat) in [(5 * n / 4, 30.0), (11 * n / 4, -30.0)] {
      let ring = g.ring_info(r)
      let c = g.ring_center(ring.start())
      let line = LonLatBox::degrees(0.0, 360.0, lat, lat)
      assert_true(full.contains(c))
      assert_false(narrow.contains(c))
      assert_eq(c.latitude_degrees(), lat)
      assert_eq(c.separation(LonLat::degrees(c.longitude_degrees(), lat)), 0.0)
      assert_eq(g.query_box(line, g.npix(), 4 * n).count(), 4 * n)
    }
  }
}

///|
test "closed latitude mask retains both boundary observations and their values" {
  let g = Grid::new(4)
  let sources = [LonLat::degrees(0.0, 30.0), LonLat::degrees(0.0, -30.0)]
  let catalog = Catalog::new(g, sources, 2)
  let means = catalog
    .bin_values([Some(12.0), Some(34.0)], [1.0, 1.0], 192)
    .means()
    .reorder(Ring)
  let mask = g.query_box(LonLatBox::degrees(0.0, 360.0, -30.0, 30.0), 192, 100)
  assert_eq(means.masked(mask).get(40), Some(12.0))
  assert_eq(means.masked(mask).get(136), Some(34.0))
  for i in [40, 136] {
    let pt = sources[if i == 40 { 0 } else { 1 }]
    assert_true(g.query_disc(pt, 0.0, 1, 1000).contains(i))
    assert_true(
      g.search_disc(pt, 0.0, 1, 1000).pixels().contains(g.ring_to_nested(i)),
    )
  }
}
