///|
test "disc queries match brute force at seam poles and large radius" {
  for n in [1, 2, 4, 8] {
    let g = Grid::new(n)
    for
      center in [
        LonLat::degrees(359.9, 0.0),
        LonLat::degrees(35.0, 90.0),
        LonLat::degrees(120.0, -70.0),
      ] {
      for radius in [0.0, 0.01, 0.4, 1.7, @math.PI] {
        let set = g.query_disc(center, radius, 1000, 10000)
        for p = 0; p < g.npix(); p = p + 1 {
          assert_eq(
            set.contains(p),
            center.separation(g.ring_center(p)) <= radius,
          )
        }
      }
    }
  }
  let g = Grid::new(8)
  assert_true(
    try {
      g.query_disc(LonLat::degrees(0.0, 0.0), 1.0, 1000, 0) |> ignore
      false
    } catch {
      _ => true
    },
  )
  assert_true(
    try {
      g.query_disc(LonLat::degrees(0.0, 0.0), @math.PI, 1, 0) |> ignore
      false
    } catch {
      _ => true
    },
  )
}

///|
test "closed hemispheres include both equatorial limbs but no point past the radius" {
  let g = Grid::new(1)
  let c = LonLat::degrees(0.0, 0.0)
  let r = @math.PI / 2.0
  let points : Array[LonLat] = []
  for i = 0; i < 12; i = i + 1 {
    points.push(g.ring_center(i))
  }
  let catalog = Catalog::new(g, points, 12)
  for delta in [-1L, 0L, 1L] {
    let radius = (r.reinterpret_as_int64() + delta).reinterpret_as_double()
    let expected = if delta < 0L {
      [0, 3, 4, 8, 11]
    } else {
      [0, 3, 4, 5, 7, 8, 11]
    }
    assert_eq(g.query_disc(c, radius, 12, 100).pixels(12), expected)
    assert_eq(g.search_disc(c, radius, 12, 100).pixels().pixels(12), expected)
    let hits = catalog.query_cone(c, radius, 12, 100)
    assert_eq(hits.length(), expected.length())
    for hit in hits {
      assert_true(expected.contains(hit.index()))
    }
    if delta >= 0L {
      assert_eq(hits[5].index(), 5)
      assert_eq(hits[6].index(), 7)
      assert_eq(hits[6].distance(), r)
    }
  }
}

///|
test "a closed polar disc includes the entire limiting ring, not a subset" {
  for n in [2, 8, 32, 8192] {
    let g = Grid::new(n)
    let r = @math.PI / 2.0 - g.ring_info(1).latitude()
    for sign in [-1.0, 1.0] {
      let c = LonLat::degrees(117.0, sign * 90.0)
      let just_below = (r.reinterpret_as_int64() - 1L).reinterpret_as_double()
      assert_eq(g.query_disc(c, r, 4, 50000).count(), 4)
      assert_eq(g.search_disc(c, r, 4, 50000).pixels().count(), 4)
      assert_eq(g.query_disc(c, just_below, 4, 50000).count(), 0)
      let points : Array[LonLat] = []
      for j = 0; j < 4; j = j + 1 {
        points.push(
          g.ring_center(if sign > 0.0 { j } else { g.npix() - 1 - j }),
        )
      }
      let cat = Catalog::new(g, points, 4)
      assert_eq(cat.query_cone(c, r, 4, 100).length(), 4)
      assert_eq(cat.query_cone(c, just_below, 4, 100).length(), 0)
    }
  }
}
