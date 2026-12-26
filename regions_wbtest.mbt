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

///|
test "degree mask from ring latitude retains both boundary observations" {
  let g = Grid::new(64)
  let north = g.ring_center(g.ring_info(121).start())
  let equator = g.ring_center(g.ring_info(128).start())
  let south = g.ring_center(g.ring_info(135).start())
  let y = north.latitude_degrees()
  let band = LonLatBox::degrees(0.0, 360.0, -y, y)
  let selected = g.query_box(band, g.npix(), 256)
  // sin(latitude)=7/96 at ring 121. Rings 121..135 contain 256 centers each.
  assert_eq(selected.count(), 15 * 256)
  assert_true(band.contains(north) && band.contains(south))
  let stats = Catalog::new(g, [north, equator, south], 3).bin_values(
    [Some(10.0), Some(20.0), Some(30.0)],
    [1.0, 1.0, 1.0],
    g.npix(),
  )
  let summary = stats
    .sums()
    .masked(selected.reorder(Nested, g.npix()))
    .summary()
    .unwrap()
  assert_eq(summary.count(), 3)
  assert_eq(summary.sum(), 60.0)
  let inner = (y.reinterpret_as_int64() - 1L).reinterpret_as_double()
  assert_eq(
    g
    .query_box(LonLatBox::degrees(0.0, 360.0, -inner, inner), g.npix(), 256)
    .count(),
    13 * 256,
  )
}

///|
test "all latitude knots are closed in their published unit without absorbing the next float" {
  for level in 0..<14 {
    let g = Grid::from_level(level)
    for i in 1..<(4 * g.nside()) {
      let ring = g.ring_info(i)
      let p = g.ring_center(ring.start())
      let y = p.latitude_degrees()
      let line = LonLatBox::degrees(0.0, 360.0, y, y)
      assert_true(line.contains(p))
      let beside = (y.reinterpret_as_int64() + 1L).reinterpret_as_double()
      assert_false(line.contains(LonLat::degrees(0.0, beside)))
      assert_false(LonLatBox::degrees(0.0, 360.0, beside, beside).contains(p))
      if level <= 5 || i == g.nside() || i == 4 * g.nside() - 1 {
        assert_eq(
          g.query_box(line, ring.count(), 4 * g.nside()).count(),
          ring.count(),
        )
        let half = LonLatBox::degrees(0.0, 180.0, y, y)
        assert_eq(
          g.query_box(half, ring.count(), 10 * g.nside()).count(),
          ring.count() / 2,
        )
      }
    }
  }
}

///|
test "closed degree bounds accept their exact radian endpoints and vice versa" {
  for i in -900..<901 {
    let y = i.to_double() / 10.0
    let p = LonLat::degrees(0.0, y)
    let q = LonLat::new(0.0, p.latitude())
    assert_true(LonLatBox::degrees(0.0, 360.0, y, y).contains(q))
    let z = q.latitude_degrees()
    assert_true(LonLatBox::degrees(0.0, 360.0, z, z).contains(q))
    assert_true(
      LonLatBox::new(0.0, 2.0 * @math.PI, q.latitude(), q.latitude()).contains(
        p,
      ),
    )
  }
}

///|
test "adjacent degree endpoints partition the same longitude on points and rings" {
  let g = Grid::new(8)
  let split = 247.50000000000003
  let a = LonLatBox::degrees(0.0, split, -90.0, 90.0)
  let b = LonLatBox::degrees(split, 1.0, -90.0, 90.0)
  assert_true(g.query_box(a, 768, 2000).contains(9))
  assert_false(g.query_box(b, 768, 2000).contains(9))
  for i in 0..<g.npix() {
    let p = g.ring_center(i)
    let x = p.longitude_degrees()
    let next = (x.reinterpret_as_int64() + 1L).reinterpret_as_double()
    let strip = LonLatBox::degrees(x, next - x, -90.0, 90.0)
    assert_true(strip.contains(p))
    assert_false(strip.contains(LonLat::degrees(next, 0.0)))
    assert_false(LonLatBox::degrees(next, 1.0, -90.0, 90.0).contains(p))
    assert_true(LonLatBox::degrees(0.0, next, -90.0, 90.0).contains(p))
  }
}

///|
test "negative seam partitions preserve western offsets in degrees and radians" {
  for step in [1.0e-14, 1.0e-15, 1.0e-16, 1.0e-19, 1.0e-100] {
    let d = LonLatBox::degrees(-step, 1.0, -1.0, 1.0)
    let r = LonLatBox::new(-step, 1.0, -1.0, 1.0)
    assert_false(d.contains(LonLat::degrees(-2.0 * step, 0.0)))
    assert_false(r.contains(LonLat::new(-2.0 * step, 0.0)))
    for i in -5..<5 {
      let west = i.to_double() * step
      let next = (i + 1).to_double() * step
      let a = LonLatBox::degrees(west, next - west, -1.0, 1.0)
      let b = LonLatBox::new(west, next - west, -1.0, 1.0)
      for j in -6..<7 {
        let x = j.to_double() * step
        assert_eq(a.contains(LonLat::degrees(x, 0.0)), i == j)
        assert_eq(b.contains(LonLat::new(x, 0.0)), i == j)
      }
    }
  }
}

///|
test "signed seam comparisons retain half-turn aliases and exclude the next sliver" {
  for start in [-180.0, 180.0, 540.0] {
    let b = LonLatBox::degrees(start, 180.0, -1.0, 1.0)
    for x in [-180.0, 180.0, -1.0e-14, -1.0e-30] {
      assert_true(b.contains(LonLat::degrees(x, 0.0)))
    }
    for x in [0.0, 360.0, 1.0e-14] {
      assert_false(b.contains(LonLat::degrees(x, 0.0)))
    }
  }
  let g = Grid::new(8)
  for west in [-2.0e-14, -1.0e-14, 0.0] {
    let b = LonLatBox::degrees(west, 1.0e-14, -90.0, 90.0)
    let selected = g.query_box(b, 768, 2000)
    for k in 0..<g.npix() {
      assert_eq(
        selected.contains(k),
        west == 0.0 && g.ring_center(k).longitude() == 0.0,
      )
    }
  }
}

///|
test "a collapsed western sliver cannot become a full turn" {
  let g = Grid::new(8)
  for west in [-45.1, -0.1, -15.2, -12.3, 314.9, -405.1] {
    let b = LonLatBox::degrees(west, 1.0e-15, -90.0, 90.0)
    assert_true(b.contains(LonLat::degrees(west, 0.0)))
    assert_false(b.contains(LonLat::degrees(123.0, 0.0)))
    let set = g.query_box(b, 0, 250)
    assert_eq(set.count(), 0)
    for k in 0..<g.npix() {
      assert_false(b.contains(g.ring_center(k)))
    }
  }
}

///|
test "vanishing box widths and complements agree with exhaustive center tests" {
  let g = Grid::new(8)
  let tau = @math.PI * 2.0
  let turn = (tau.reinterpret_as_int64() - 1L).reinterpret_as_double()
  for x in [-0.8, -0.1, 0.4, 3.1, 5.3, 101.0, -130.1, -1.0e30] {
    for
      b in [
        LonLatBox::new(x, 1.0e-19, -1.5, 1.5),
        LonLatBox::new(x, turn, -1.5, 1.5),
        LonLatBox::degrees(x, 1.0e-19, -90.0, 90.0),
        LonLatBox::degrees(x, 359.99999999999994, -90.0, 90.0),
      ] {
      let wide = b.width > @math.PI
      let set = g.query_box(b, g.npix(), 2200)
      assert_eq(set.count(), if wide { g.npix() } else { 0 })
      for i in 0..<g.npix() {
        let p = g.ring_center(i)
        assert_eq(b.contains(p), wide)
        assert_eq(b.contains(LonLat::new(p.longitude(), p.latitude())), wide)
      }
    }
  }
}

///|
test "complementary degree boxes agree on shared mixed-unit meridians" {
  for d in [-30.0, -60.0, -82.5, -135.0, -165.0, -0.1] {
    let first = LonLatBox::degrees(d, 180.0, -90.0, 90.0)
    let second = LonLatBox::degrees(d + 180.0, 180.0, -90.0, 90.0)
    let a = LonLat::degrees(d, 0.0)
    for
      p in [
        a,
        LonLat::degrees(360.0 + d, 0.0),
        LonLat::new(a.longitude(), 0.0),
        LonLat::new(deg_to_rad(d), 0.0),
      ] {
      assert_true(first.contains(p))
      assert_false(second.contains(p))
    }
    for r in [a.longitude(), deg_to_rad(d)] {
      for i in [-1L, 1L] {
        let q = LonLat::new(
          (r.reinterpret_as_int64() + i).reinterpret_as_double(),
          0.0,
        )
        assert_eq(first.contains(q), (r > 0.0) == (i > 0L))
        assert_eq(first.contains(q), !second.contains(q))
      }
      assert_true(LonLatBox::new(r, 1.0, -1.0, 1.0).contains(a))
    }
  }
}

///|
test "mixed unit partitions reduce multi-turn decimals before projecting" {
  // Only call two boxes complementary when west + width actually
  // evaluates to the requested decimal endpoint in the input unit.
  for d in [-719.9, -232.25, 360.1, 721.1] {
    let p = LonLat::degrees(d, 0.0)
    let q = LonLat::new(p.longitude(), 0.0)
    assert_eq(p.separation(q), 0.0)
    assert_true(LonLatBox::degrees(d, 180.0, -90.0, 90.0).contains(q))
    assert_false(LonLatBox::degrees(d + 180.0, 180.0, -90.0, 90.0).contains(q))
  }
  // -359.9 + 180 + 180 evaluates to 0.10000000000002274, not 0.1.
  // Do not erase that real offset; test the two endpoints separately.
  let start = LonLat::degrees(-359.9, 0.0)
  let x = LonLat::new(start.longitude(), 0.0)
  let east = -359.9 + 180.0 + 180.0
  assert_eq(start.longitude_degrees(), 0.1)
  let box = LonLatBox::degrees(-359.9, 180.0, -90.0, 90.0)
  let strip = LonLatBox::degrees(0.1, east - 0.1, -90.0, 90.0)
  for p in [start, x] {
    assert_true(box.contains(p))
    assert_true(strip.contains(p))
  }
  assert_false(strip.contains(LonLat::degrees(east, 0.0)))
}

///|
test "near-antipodal polygon is invariant under decimal whole turns" {
  let north = LonLat::degrees(90.1, 89.99)
  let south = LonLat::degrees(90.1, -89.99)
  for d in [0.1, 360.1, 720.1, 3600000.1, -359.9, -719.9] {
    let p = SphericalPolygon::new(
      [
        LonLat::degrees(d, 0.0),
        LonLat::degrees(180.1, 1.0e-10),
        LonLat::degrees(90.1, 0.0),
      ],
      3,
    )
    assert_true(p.contains(north))
    assert_false(p.contains(south))
  }
}

///|
test "when the width is lost on addition, use the same normalized west for both endpoints" {
  for west in [3600000.1, -3599999.9] {
    let start = LonLat::degrees(0.1, 0.0)
    for
      (width, east) in [
        (0.01, 0.11),
        (0.1, 0.2),
        (0.2, 0.3),
        (359.91, 0.01),
        (1.0e-15, 0.1 + 1.0e-15),
      ] {
      let b = LonLatBox::degrees(west, width, -90.0, 90.0)
      assert_true(b.contains(start))
      let edge = LonLat::degrees(east, 0.0)
      assert_false(b.contains(edge))
      assert_false(b.contains(LonLat::new(edge.longitude(), 0.0)))
      assert_false(b.contains(LonLat::degrees(east + 1.0e-11, 0.0)))
      assert_true(
        b.contains(
          LonLat::degrees(
            (east.reinterpret_as_int64() - 1L).reinterpret_as_double(),
            0.0,
          ),
        ),
      )
    }
  }

  let g = Grid::new(1)
  let b = LonLatBox::degrees(4230.1, 89.9, -1.0, 1.0)
  assert_false(b.contains(g.ring_center(4)))
  assert_false(g.query_box(b, 12, 128).contains(4))
}
