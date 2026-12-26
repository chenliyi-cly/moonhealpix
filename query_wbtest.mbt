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

///|
test "closed cones are invariant under rotation in degree coordinates" {
  let grid = Grid::new(4)
  let r = @math.PI / 2.0
  let smaller = (r.reinterpret_as_int64() - 1L).reinterpret_as_double()
  for i in 0..<360 {
    let x = i.to_double()
    let center = LonLat::degrees(x, 0.0)
    let east = LonLat::degrees(x + 90.0, 0.0)
    let west = LonLat::degrees(x - 90.0, 0.0)
    let cat = Catalog::new(grid, [east, west], 2)
    assert_eq(cat.query_cone(center, r, 2, 32).length(), 2)
    assert_eq(cat.query_cone(center, smaller, 2, 32).length(), 0)
    assert_eq(east.separation(center), r)
    assert_eq(west.separation(center), r)
  }
  // Ring 3 has 12 centers at 15 + 30*j degrees. Its two limbs are
  // perpendicular to the equatorial axis independently of latitude.
  let axis = LonLat::degrees(15.0, 0.0)
  for radius in [r, smaller] {
    let ring = grid.query_disc(axis, radius, 192, 1000)
    let nested = grid.search_disc(axis, radius, 192, 1000).pixels()
    for i in [15, 21] {
      assert_eq(ring.contains(i), radius == r)
      assert_eq(nested.contains(grid.ring_to_nested(i)), radius == r)
    }
  }
}

///|
test "a real offset from quadrature must not be snapped to the closed limb" {
  let r = @math.PI / 2.0
  let axis = LonLat::degrees(6.0, 0.0)
  let limb = 96.0.reinterpret_as_int64()
  let before = LonLat::degrees((limb - 1L).reinterpret_as_double(), 0.0)
  let after = LonLat::degrees((limb + 1L).reinterpret_as_double(), 0.0)
  assert_true(axis.separation(before) < r)
  assert_true(axis.separation(after) > r)
  let pts = [before, LonLat::degrees(96.0, 0.0), after]
  let cat = Catalog::new(Grid::new(2), pts, 3)
  let found = cat.query_cone(axis, r, 3, 64)
  assert_eq(found.map(hit => hit.index()), [0, 1])
}

///|
test "decimal and rational ring axes do not lose either closed limb" {
  let half = @math.PI / 2.0
  for i in 0..<3600 {
    let c = LonLat::degrees(i.to_double() / 10.0, 0.0)
    let p = LonLat::degrees((i + 900).to_double() / 10.0, 0.0)
    assert_eq(c.separation(p), half)
    assert_eq(p.separation(c), half)
    assert_eq(
      LonLat::new(c.longitude(), 0.0).separation(
        LonLat::new(p.longitude(), 0.0),
      ),
      half,
    )
  }
  // The polar ring n has 4*n centers. The limb index follows directly
  // from the integer phase, even if 45/n is not a binary fraction.
  let g = Grid::new(32)
  for n in 1..<32 {
    for j in 0..<(4 * n) {
      let x = (2 * j + 1).to_double() * 45.0 / n.to_double()
      let c = LonLat::degrees(x, 0.0)
      for delta in [n, 3 * n] {
        let p = g.ring_center(2 * n * (n - 1) + (j + delta) % (4 * n))
        assert_eq(c.separation(p), half)
        assert_eq(p.separation(c), half)
      }
    }
  }
}

///|
test "same longitude and opposite meridians retain latitude precision" {
  let r = @math.PI / 6.0
  for i in 0..<150 {
    let y = i.to_double() - 90.0
    let p = LonLat::degrees(27.0, y)
    assert_eq(p.separation(LonLat::degrees(27.0, y + 30.0)), r)
  }
  let a = LonLat::degrees(18.0, 89.99999999999999)
  let b = LonLat::degrees(198.0, 89.99999999999999)
  assert_true(a.separation(b) > 0.0)
  assert_eq(a.separation(b), b.separation(a))
}

///|
test "the two signed sides of zero are tied at a closed cone boundary" {
  let grid = Grid::new(8)
  for x in [0.1, 1.0 / 3600.0, 1.0e-12, 1.0e-16] {
    let radius = LonLat::degrees(x, 0.0).longitude()
    let below = (radius.reinterpret_as_int64() - 1L).reinterpret_as_double()
    for
      (west, east) in [
        (LonLat::degrees(-x, 0.0), LonLat::degrees(x, 0.0)),
        (LonLat::new(-radius, 0.0), LonLat::new(radius, 0.0)),
      ] {
      let cat = Catalog::new(grid, [west, east], 2)
      for center in [LonLat::degrees(0.0, 0.0), LonLat::new(0.0, 0.0)] {
        assert_eq(cat.query_cone(center, radius, 2, 32).map(h => h.index()), [
          0, 1,
        ])
        assert_eq(cat.query_cone(center, below, 2, 32).length(), 0)
        assert_eq(
          cat.query_cone(center, 2.0 * radius, 2, 32).map(h => h.index()),
          [0, 1],
        )
        assert_eq(west.separation(center), radius)
        assert_eq(east.separation(west), 2.0 * radius)
      }
    }
  }
}

///|
test "opposite points across the seam retain the small angular complement" {
  for x in [0.1, 1.0 / 3600.0, 1.0e-12, 1.0e-16] {
    for sign in [1.0, -1.0] {
      let a = LonLat::degrees(sign * x, 0.0)
      let b = LonLat::degrees(180.0, 0.0)
      let (d, opposite) = longitude_arc(a, b)
      assert_eq(opposite, deg_to_rad(x))
      assert_eq(d > 0.0, sign > 0.0)
      let (reverse, residual) = longitude_arc(b, a)
      assert_eq(reverse, -d)
      assert_eq(residual, opposite)
    }
  }
}

///|
test "western sources closer than one wrapped ulp remain distinguishable" {
  let g = Grid::new(8)
  for
    (a, b) in [
      (LonLat::new(-1.0e-17, 0.0), LonLat::new(-2.0e-17, 0.0)),
      (LonLat::degrees(-1.0e-15, 0.0), LonLat::degrees(-2.0e-15, 0.0)),
    ] {
    let cat = Catalog::new(g, [a, b], 2)
    assert_true(a.separation(b) > 0.0)
    assert_eq(cat.query_cone(a, 0.0, 2, 32).map(h => h.index()), [0])
  }
}

///|
test "closed decimal longitude cones agree after translating or wrapping in degrees" {
  let g = Grid::new(8)
  let r = deg_to_rad(0.1)
  for
    (left, center, right) in [
      (359.9, 0.0, 0.1),
      (10.0, 10.1, 10.2),
      (-120.6, -120.5, -120.4),
    ] {
    let cat = Catalog::new(
      g,
      [LonLat::degrees(left, 0.0), LonLat::degrees(right, 0.0)],
      2,
    )
    let q = LonLat::degrees(center, 0.0)
    assert_eq(cat.query_cone(q, r, 2, 32).map(h => h.index()), [0, 1])
    assert_eq(
      cat
      .query_cone(
        q,
        (r.reinterpret_as_int64() - 1L).reinterpret_as_double(),
        2,
        32,
      )
      .length(),
      0,
    )
  }
  let farther = (359.9.reinterpret_as_int64() - 1L).reinterpret_as_double()
  let closer = (359.9.reinterpret_as_int64() + 1L).reinterpret_as_double()
  let o = LonLat::degrees(0.0, 0.0)
  assert_true(o.separation(LonLat::degrees(farther, 0.0)) > r)
  assert_true(o.separation(LonLat::degrees(closer, 0.0)) < r)
}
