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

///|
test "across either pole the closed cone includes both tied decimal sources" {
  let g = Grid::new(64)
  for sign in [1.0, -1.0] {
    let q = LonLat::degrees(0.0, sign * 89.8)
    let pole = LonLat::degrees(0.0, sign * 90.0)
    let across = LonLat::degrees(180.0, sign * 89.8)
    let along = LonLat::degrees(0.0, sign * 89.4)
    let cat = Catalog::new(g, [across, along], 2)
    let r = deg_to_rad(0.4)
    assert_eq(cat.query_cone(q, r, 2, 50).map(h => h.index()), [0, 1])
    assert_eq(
      q.separation(across),
      q.separation(pole) + pole.separation(across),
    )
    assert_eq(cat.search_cone(q, 2.0 * r, 2, 50).hits().map(h => h.index()), [
      0, 1,
    ])
    let inner = (r.reinterpret_as_int64() - 1L).reinterpret_as_double()
    assert_eq(cat.query_cone(q, inner, 2, 50).length(), 0)
  }
}

///|
test "opposite meridian distances use signed integer decimal latitude sums" {
  for i in 1..<1000 {
    for sign in [1.0, -1.0] {
      let a = sign * (9000 - i).to_double() / 100.0
      for b in [9000 - i, 9000 - 2 * i, i - 8999] {
        let x = LonLat::degrees(-10.3, a)
        let y = LonLat::degrees(169.7, sign * b.to_double() / 100.0)
        let distance = deg_to_rad(
          (18000 - (9000 - i + b).abs()).to_double() / 100.0,
        )
        assert_eq(x.separation(y), distance)
        assert_eq(y.separation(x), distance)
      }
    }
  }
}

///|
test "published degree centers remain exact zero-radius targets after reloading" {
  for n in [4, 16, 64, 8192] {
    let g = Grid::new(n)
    for i in [1, n - 1, n, n + 1, 2 * n - 1, 3 * n + 1, 4 * n - 1] {
      let p = g.ring_info(i).start()
      let pt = g.ring_center(p)
      let q = LonLat::degrees(pt.longitude_degrees(), pt.latitude_degrees())
      assert_eq(q.separation(pt), 0.0)
      assert_eq(pt.separation(q), 0.0)
      let cat = Catalog::new(g, [pt], 1)
      assert_eq(cat.query_cone(q, 0.0, 1, 16).length(), 1)
      assert_true(g.query_disc(q, 0.0, 1, 10 * n).contains(p))
      assert_true(
        g.search_disc(q, 0.0, 1, 10000).pixels().contains(g.ring_to_nested(p)),
      )
    }
  }
}

///|
test "vector round trips preserve cone membership and ties including the western quadrant" {
  let g = Grid::new(1)
  let p = LonLat::degrees(270.0, 0.0).vector().lonlat()
  let cat = Catalog::new(
    g,
    [LonLat::degrees(0.0, 0.0), g.ring_center(4), LonLat::degrees(180.0, 0.0)],
    3,
  )
  assert_eq(cat.query_cone(p, @math.PI / 2.0, 3, 50).map(h => h.index()), [
    0, 1, 2,
  ])
  for i in 0..<360 {
    let q = LonLat::degrees(i.to_double(), 0.0)
    let source = LonLat::degrees((i + 1).to_double(), 0.0)
    assert_eq(q.vector().lonlat().separation(source), deg_to_rad(1.0))
    assert_eq(q.separation(source.vector().lonlat()), deg_to_rad(1.0))
    assert_eq(
      LonLat::new(q.longitude(), 0.0).separation(source),
      deg_to_rad(1.0),
    )
  }
}

///|
test "zero cones keep the two neighbours of a meridian across signed aliases" {
  for n in [1, 8, 8192] {
    let g = Grid::new(n)
    for d in [1.0, 11.25, 22.5, 45.0, 90.0, 135.0] {
      for radians in [false, true] {
        let x = if radians { deg_to_rad(d) } else { d }
        let a = (x.reinterpret_as_int64() - 1L).reinterpret_as_double()
        let b = (x.reinterpret_as_int64() + 1L).reinterpret_as_double()
        fn point(v : Double) -> LonLat raise HealpixError {
          if radians {
            LonLat::new(v, 0.0)
          } else {
            LonLat::degrees(v, 0.0)
          }
        }
        let west = point(-b)
        let center = point(-x)
        let east = point(-a)
        let cat = Catalog::new(g, [west, center, east], 3)
        let wrapped = if radians {
          // Only rotations whose difference is exactly one turn are aliases.
          if 2.0 * @math.PI - x - 2.0 * @math.PI != -x {
            continue
          }
          point(2.0 * @math.PI - x)
        } else {
          point(360.0 - x)
        }
        for c in [center, wrapped] {
          assert_eq(cat.query_cone(c, 0.0, 3, 256).map(h => h.index()), [1])
          assert_eq(c.separation(center), 0.0)
          for p in [west, east] {
            assert_true(c.separation(p) > 0.0)
            assert_eq(c.separation(p), p.separation(c))
          }
        }
      }
    }
  }
  assert_eq(
    LonLat::degrees(-0.1, 0.0).separation(LonLat::degrees(359.9, 0.0)),
    0.0,
  )
}

///|
test "rotated center must not absorb a neighbour of a signed quarter turn" {
  let g = Grid::new(1)
  let p = g.ring_center(4)
  for radians in [false, true] {
    let q = if radians { @math.PI / 2.0 } else { 90.0 }
    let a = (q.reinterpret_as_int64() - 1L).reinterpret_as_double()
    let b = (q.reinterpret_as_int64() + 1L).reinterpret_as_double()
    fn point(v : Double) -> LonLat raise HealpixError {
      if radians {
        LonLat::new(v, 0.0)
      } else {
        LonLat::degrees(v, 0.0)
      }
    }
    let near = point(-a)
    let far = point(-b)
    let cat = Catalog::new(g, [near, point(-q), far], 3)
    assert_eq(cat.query_cone(p, @math.PI / 2.0, 3, 256).map(h => h.index()), [
      0, 1,
    ])
    assert_true(near.separation(p) < @math.PI / 2.0)
    assert_true(p.separation(far) > @math.PI / 2.0)
  }
}

///|
test "last longitude before a turn is not every western approach to zero" {
  let g = Grid::new(2)
  let a = LonLat::degrees(-1.0e-14, 2.0e-14)
  let b = LonLat::degrees(359.99999999999994, 2.0e-14)
  let c = LonLat::degrees(359.99999999999994 - 360.0, 2.0e-14)
  let cat = Catalog::new(g, [a, b, c], 3)
  assert_eq(b.separation(c), 0.0)
  assert_true(a.separation(b) > 0.0)
  assert_eq(a.separation(b), a.separation(c))
  assert_eq(cat.query_cone(a, 0.0, 3, 256).map(h => h.index()), [0])
  for p in [b, c] {
    assert_eq(cat.query_cone(p, 0.0, 3, 256).map(h => h.index()), [1, 2])
  }
}

///|
test "a decimal preimage must not collapse distinct raw radians across the seam" {
  let g = Grid::new(8)
  let turn = 2.0 * @math.PI
  // The first two stored radians differ by one exact binary64 turn.
  // The third differs from the first by one ulp. Decoding the last two
  // back to decimal degrees would lose that ulp.
  let x = 0.01687378866674205
  let y = x - turn
  let z = (x.reinterpret_as_int64() + 1L).reinterpret_as_double()
  assert_eq(y + turn, x)
  for lat in [0.0, 0.7, -0.97] {
    let a = LonLat::new(x, lat)
    let b = LonLat::new(y, lat)
    let c = LonLat::new(z, lat)
    let cat = Catalog::new(g, [a, b, c], 3)
    assert_eq(a.separation(b), 0.0)
    assert_true(a.separation(c) > 0.0)
    assert_eq(a.separation(c), b.separation(c))
    for o in [a, b] {
      assert_eq(cat.query_cone(o, 0.0, 3, 128).map(h => h.index()), [0, 1])
    }
    assert_eq(cat.query_cone(c, 0.0, 3, 128).map(h => h.index()), [2])
  }
}

///|
test "wrapped degree longitudes survive reloading public radians in zero cones" {
  let g = Grid::new(16)
  for
    (lon, exact) in [
      (-30.0, false),
      (-165.0, true),
      (-7.5, false),
      (-0.1, false),
      (-200.5, true),
      (-232.2, true),
      (-330.0, false),
      (330.0, true),
      (-390.0, false),
    ] {
    for y in [0.0, 22.0, -65.0] {
      let a = LonLat::degrees(lon, y)
      let b = LonLat::new(a.longitude(), a.latitude())
      let c = LonLat::new(deg_to_rad(lon % 360.0), a.latitude())
      let cat = Catalog::new(g, [a, b, c], 3)
      // The normalized public projection is the degree point's unique
      // radian representative. Projecting the original signed value can
      // yield a second, distinct raw phase; compare with that phase too.
      assert_eq(a.separation(b), 0.0)
      assert_eq(b.separation(a), 0.0)
      assert_eq(a.separation(c), b.separation(c))
      assert_eq(c.separation(a), c.separation(b))
      assert_eq(a.separation(c) == 0.0, exact)
      let both = if exact { [0, 1, 2] } else { [0, 1] }
      for q in [a, b] {
        assert_eq(cat.query_cone(q, 0.0, 3, 128).map(h => h.index()), both)
      }
      assert_eq(
        cat.query_cone(c, 0.0, 3, 128).map(h => h.index()),
        if exact {
          [0, 1, 2]
        } else {
          [2]
        },
      )
      for i in [-1L, 1L] {
        let adjacent = LonLat::new(
          (b.longitude().reinterpret_as_int64() + i).reinterpret_as_double(),
          a.latitude(),
        )
        assert_true(a.separation(adjacent) > 0.0)
      }
    }
  }
  let near = LonLat::degrees(-1.0e-14, 0.0)
  assert_true(near.separation(LonLat::new(near.longitude(), 0.0)) > 0.0)
}

///|
test "decimal aliases use one direction for tree pruning and exact cone tests" {
  let g = Grid::new(1)
  let other = LonLat::degrees(1.0, 0.0)
  for d in [3600000.1, 720.1, 360.1, -359.9, -719.9, -3599999.9] {
    let a = LonLat::degrees(d, 0.0)
    let b = LonLat::new(a.longitude(), 0.0)
    let origin = LonLat::degrees(0.1, 0.0)
    for sample in [[b], [b, other]] {
      let cat = Catalog::new(g, sample, 2)
      assert_eq(cat.query_cone(a, 1.0e-13, 2, 256).map(x => x.index()), [0])
      assert_eq(cat.query_cone(a, 0.0, 2, 256).map(x => x.index()), [0])
    }
    assert_eq(a.separation(origin), 0.0)
    assert_eq(a.vector(), origin.vector())
    assert_eq(
      Catalog::new(g, [a], 1).query_cone(origin, 0.0, 1, 256).length(),
      1,
    )
  }
}

///|
test "a mixed-unit meridian cannot bridge two different zero cones" {
  let g = Grid::new(4)
  let a = LonLat::new(-4.319689898685966, 0.0)
  let b = LonLat::degrees(112.5, 0.0)
  let c = LonLat::new(1.9634954084936207, 0.0)
  let cat = Catalog::new(g, [a, b, c], 3)
  assert_eq(g.lonlat_to_nested(a), 86)
  assert_eq(g.lonlat_to_nested(b), 85)
  assert_eq(g.lonlat_to_nested(c), 85)
  assert_eq(b.separation(c), 0.0)
  assert_true(a.separation(c) > 0.0)
  assert_eq(a.separation(b), a.separation(c))
  assert_eq(b.separation(a), a.separation(c))
  assert_eq(cat.query_cone(a, 0.0, 3, 256).map(h => h.index()), [0])
  for p in [b, c] {
    assert_eq(cat.query_cone(p, 0.0, 3, 256).map(h => h.index()), [1, 2])
    assert_eq(cat.query_cone(p, p.separation(a), 3, 256).map(h => h.index()), [
      1, 2, 0,
    ])
  }
}

///|
test "signed and public radian projections have the same zero classes as raw phases" {
  for i in 1..<8192 {
    let x = i.to_double() * 360.0 / 8192.0
    let p = LonLat::degrees(x, 0.0)
    let a = LonLat::new(p.longitude(), 0.0)
    let b = LonLat::new(deg_to_rad(x - 360.0), 0.0)
    assert_eq(p.separation(a), 0.0)
    assert_eq(p.separation(b), a.separation(b))
    assert_eq(b.separation(p), b.separation(a))
    for offset in [1L, -1L] {
      let q = LonLat::new(
        (a.longitude().reinterpret_as_int64() + offset).reinterpret_as_double(),
        0.0,
      )
      assert_true(q.separation(p) > 0.0)
      assert_eq(q.separation(p), q.separation(a))
    }
  }
}

///|
test "only one adjacent degree can own a rounded radian zero cone" {
  let g = Grid::new(4)
  let a = LonLat::degrees(0.03, 0.0)
  let b = LonLat::new(a.longitude(), 0.0)
  let c = LonLat::degrees(0.029999999999999995, 0.0)
  assert_eq(a.longitude(), c.longitude())
  let cat = Catalog::new(g, [a, b, c], 3)
  for p in [a, b] {
    assert_eq(cat.query_cone(p, 0.0, 3, 128).map(h => h.index()), [0, 1])
    assert_true(p.separation(c) > 0.0)
    assert_eq(p.separation(c), c.separation(p))
  }
  assert_eq(cat.query_cone(c, 0.0, 3, 128).map(h => h.index()), [2])
  let x = LonLat::degrees(-0.087890625, 0.0)
  let y = LonLat::new(-deg_to_rad(0.087890625), 0.0)
  assert_true(x.separation(y) > 0.0)
  assert_true(x != y)
}

///|
test "a ring knot and its degree and radian reloads share a zero cone" {
  let g = Grid::new(8192)
  for k in [1, 3, 4, 5, 7, 8191, 8192, 12288, 16384, 24576, 32765, 32767] {
    let h = g.ring_info(k)
    let a = g.ring_center(h.start() + h.count() / 3)
    let x = a.longitude_degrees()
    let y = a.latitude_degrees()
    let b = LonLat::degrees(x, y)
    let c = LonLat::new(a.longitude(), a.latitude())
    for p in [a, b, c] {
      for q in [a, b, c] {
        assert_eq(p.separation(q), 0.0)
      }
      for offset in [-1L, 1L] {
        let neighbour = LonLat::degrees(
          (x.reinterpret_as_int64() + offset).reinterpret_as_double(),
          y,
        )
        assert_true(p.separation(neighbour) > 0.0)
        if y != 0.0 {
          let shifted = LonLat::degrees(
            x,
            (y.reinterpret_as_int64() + offset).reinterpret_as_double(),
          )
          assert_true(p.separation(shifted) > 0.0)
        }
      }
    }
  }
}

///|
test "a shifted binary neighbour cannot borrow a decimal meridian through radians" {
  let g = Grid::new(16)
  let a = LonLat::degrees(232.01, 0.0)
  let b = LonLat::new(a.longitude(), 0.0)
  let c = LonLat::degrees(-127.99000000000001, 0.0)
  let cat = Catalog::new(g, [a, b, c], 3)
  assert_eq(a.separation(b), 0.0)
  assert_true(a.separation(c) > 0.0)
  assert_eq(a.separation(c), b.separation(c))
  assert_eq(c.separation(a), c.separation(b))
  assert_eq(cat.query_cone(c, 0.0, 3, 128).map(h => h.index()), [2])
  for q in [a, b] {
    assert_eq(cat.query_cone(q, 0.0, 3, 128).map(h => h.index()), [0, 1])
  }
  for i in 1..<3600 {
    let x = i.to_double() / 10.0
    let p = LonLat::degrees(x, 0.0)
    let q = LonLat::new(p.longitude(), 0.0)
    for y in [x - 360.0, x + 360.0] {
      for j in [-1L, 0L, 1L] {
        let r = LonLat::degrees(
          (y.reinterpret_as_int64() + j).reinterpret_as_double(),
          0.0,
        )
        assert_eq(p.separation(r) == 0.0, q.separation(r) == 0.0)
      }
    }
  }
}

///|
test "decimal ring centers and their degree reloads use one meridian key" {
  let g = Grid::new(8192)
  for k in [25, 50, 75, 100, 125, 200, 500, 625, 1250, 2500, 5000] {
    let h = g.ring_info(k)
    let a = g.ring_center(h.start() + (k * 51563 + 11) % h.count())
    let x = a.longitude_degrees()
    let y = a.latitude_degrees()
    let b = LonLat::degrees(x, y)
    let c = LonLat::degrees(x - 360.0, y)
    let r = LonLat::new(a.longitude(), a.latitude())
    if k == 25 {
      assert_eq(x, 311.4)
      assert_true(b.separation(c) > 0.0)
      let cat = Catalog::new(g, [a, b, c, r], 4)
      for q in [a, b, r] {
        assert_eq(cat.query_cone(q, 0.0, 4, 1024).map(h => h.index()), [0, 1, 3])
      }
      assert_eq(cat.query_cone(c, 0.0, 4, 1024).map(h => h.index()), [2])
    }
    assert_eq(a.separation(b), 0.0)
    assert_eq(a.separation(r), 0.0)
    assert_eq(a.separation(c) == 0.0, b.separation(c) == 0.0)
    assert_eq(a.separation(c) == 0.0, r.separation(c) == 0.0)
  }
}

///|
test "equivalent source coordinates cannot split a closed cone or its ties" {
  let g = Grid::new(8)
  for i in 0..<360 {
    let axis = LonLat::degrees(i.to_double() + 1.0 / 3.0, 0.0)
    let a = LonLat::degrees((i + 1).to_double(), 0.0)
    let b = LonLat::new(a.longitude(), a.latitude())
    assert_true(a == b)
    let c = Catalog::new(g, [a, b], 2)
    let r = deg_to_rad(2.0 / 3.0)
    let ids = c.query_cone(axis, r, 2, 100).map(h => h.index())
    assert_true(ids.is_empty() || ids == [0, 1])
    if i == 0 {
      assert_eq(ids, [0, 1])
    }
    for origin in [axis, LonLat::degrees(44.7, 80.0), LonLat::new(0.97, -0.4)] {
      let d = origin.separation(a)
      assert_eq(d, origin.separation(b))
      assert_eq(d, b.separation(origin))
      assert_eq(c.query_cone(origin, d, 2, 100).map(h => h.index()), [0, 1])
    }
  }
}

///|
test "ring reloads keep third-point distances and closed limiting circles" {
  let pole = LonLat::degrees(0.0, 90.0)
  for level in 0..<14 {
    let g = Grid::from_level(level)
    for i in [0, g.npix() / 3, g.npix() - 1] {
      let p = g.ring_center(i)
      let q = LonLat::degrees(p.longitude_degrees(), p.latitude_degrees())
      let r = LonLat::new(p.longitude(), p.latitude())
      let cat = Catalog::new(g, [p, q, r], 3)
      for origin in [pole, LonLat::degrees(21.7, -7.2), LonLat::new(1.2, 0.34)] {
        let radius = origin.separation(p)
        assert_eq(cat.query_cone(origin, radius, 3, 100).map(h => h.index()), [
          0, 1, 2,
        ])
        assert_eq(radius, origin.separation(q))
        assert_eq(radius, origin.separation(r))
      }
    }
  }
}

///|
test "a rational polar meridian keeps its quarter turn and near-antipodal edge on reload" {
  let g = Grid::new(8)
  let p = g.ring_center(88)
  let q = LonLat::degrees(p.longitude_degrees(), p.latitude_degrees())
  let r = LonLat::new(p.longitude(), p.latitude())
  let b = LonLat::degrees(37.0 * 45.0 / 7.0, -48.14120779429)
  let c = LonLat::degrees(328.0, 0.0)
  let h = Grid::new(32)
  let axis = LonLat::degrees(51.0 * 45.0 / 7.0, 0.0)
  let original = SphericalPolygon::new([p, b, c], 3)
  let expected = h.query_polygon(original, h.npix(), 100000)
  for point in [q, r] {
    let shape = SphericalPolygon::new([point, b, c], 3)
    assert_eq(
      h.query_polygon(shape, h.npix(), 100000).ranges(),
      expected.ranges(),
    )
    assert_eq(axis.separation(point), @math.PI / 2.0)
  }
}

///|
test "two tiny degree offsets combine before rounding a distance to radians" {
  let g = Grid::new(1)
  let a = LonLat::degrees(0.0, 0.0)
  for
    (k, n) in [
      (20L, 0L),
      (21L, 1L),
      (24L, 1L),
      (60L, 1L),
      (61L, 2L),
      (120L, 3L),
    ] {
    let d = k.reinterpret_as_double()
    let b = LonLat::degrees(-d, d)
    let r = n.reinterpret_as_double()
    assert_eq(a.separation(b), r)
    assert_eq(b.separation(a), r)
    if n > 0L {
      let c = Catalog::new(g, [b], 1)
      assert_eq(c.query_cone(a, 0.0, 1, 5).length(), 0)
      assert_eq(g.query_disc(b, 0.0, 12, 100).count(), 0)
      assert_eq(c.query_cone(a, r, 1, 5).length(), 1)
    }
  }
}

///|
test "a signed radian which falls on a different side cannot borrow the public zero cone" {
  for (x, y) in [(74.6, 10.0), (247.5, 1.0e-14), (247.5, 10.0), (285.0, 0.0)] {
    let p = LonLat::degrees(x, y)
    let q = LonLat::new(p.longitude() - 2.0 * @math.PI, p.latitude())
    let h = Grid::new(4)
    let b = LonLatBox::degrees(x, 1.0, -90.0, 90.0)
    let g = Grid::new(2)
    let cat = Catalog::new(h, [p, q], 2)
    let same = p.separation(q) == 0.0
    assert_eq(p.separation(q), q.separation(p))
    assert_eq(cat.query_cone(p, 0.0, 2, 128).length(), if same { 2 } else { 1 })
    if same {
      assert_eq(b.contains(p), b.contains(q))
      assert_eq(h.lonlat_to_nested(p), h.lonlat_to_nested(q))
      assert_eq(
        g.bilinear_interpolation_weights(p, Ring),
        g.bilinear_interpolation_weights(q, Ring),
      )
    }
  }
}

///|
test "a selected inverse beyond nanodegrees has one distance to a third point" {
  let origin = LonLat::degrees(-1.0, 2.0)
  for (x, y) in [(3.0 / 997.0, 0.0), (25.961538461538453, 30.0)] {
    let a = LonLat::degrees(x, y)
    let b = LonLat::new(a.longitude(), a.latitude())
    assert_eq(a.separation(b), 0.0)
    assert_eq(a.separation(origin), b.separation(origin))
    assert_eq(a.vector().components(), b.vector().components())
  }
}

///|
test "reversible off-grid meridians agree on edge ownership and zero-cone ties" {
  let axis = LonLat::degrees(-1.0, 2.0)
  for
    (x, y, n, signed) in [
      (-523.4318181818181, -69.79389373110557, 1024, false),
      (-303.2608695652174, 73.12688191450309, 512, false),
      (-227.70833333333331, -70.16502666715499, 1024, true),
      (-72.15517241379314, 30.0, 1024, true),
      (102.60000000000002, -52.801853781730614, 1024, true),
    ] {
    let g = Grid::new(n)
    let a = LonLat::degrees(x, y)
    let b = LonLat::new(a.longitude(), a.latitude())
    let c = if signed {
      LonLat::new(a.longitude() - 2.0 * @math.PI, a.latitude())
    } else {
      b
    }
    let cat = Catalog::new(g, [a, b, c], 3)
    let box = LonLatBox::degrees(x, 0.25, y, y)
    let previous = LonLatBox::degrees(x - 0.25, 0.25, y, y)
    for p in [a, b, c] {
      assert_eq(a.separation(p), 0.0)
      assert_eq(g.lonlat_to_nested(a), g.lonlat_to_nested(p))
      assert_eq(g.lonlat_to_ring(a), g.lonlat_to_ring(p))
      assert_true(box.contains(p))
      assert_false(previous.contains(p))
      assert_eq(axis.separation(a), axis.separation(p))
      assert_eq(a.vector().components(), p.vector().components())
      assert_eq(cat.query_cone(p, 0.0, 3, 256).map(h => h.index()), [0, 1, 2])
    }
    assert_eq(
      cat.query_cone(axis, axis.separation(a), 3, 256).map(h => h.index()),
      [0, 1, 2],
    )
  }
}

///|
test "a rounded signed grid meridian cannot absorb a raw neighbour through a turn" {
  let g = Grid::new(8192)
  for
    (x, y, first, second) in [
      (0.0370072865077411, 1.0e-18, 402636993, 402604225),
      (0.05062136600022615, 0.0, 402637063, 402637064),
    ] {
    let p = LonLat::new(x, y)
    let q = LonLat::new(x - 2.0 * @math.PI, y)
    assert_eq(p.longitude(), q.longitude())
    assert_eq(g.lonlat_to_ring(p), first)
    assert_eq(g.lonlat_to_ring(q), second)
    assert_true(p.separation(q) > 0.0)
    assert_eq(p.separation(q), q.separation(p))
    let cat = Catalog::new(g, [p, q], 2)
    assert_eq(cat.query_cone(p, 0.0, 2, 512).map(h => h.index()), [0])
    assert_eq(cat.query_cone(q, 0.0, 2, 512).map(h => h.index()), [1])
  }
}

///|
test "an inverse degree beside a raw equatorial vertex is not the vertex" {
  let g = Grid::new(8192)
  for i in [11, 15] {
    let d = i.to_double() * 90.0 / 8192.0
    let x = (d.reinterpret_as_int64() - 1L).reinterpret_as_double()
    let p = LonLat::degrees(x, 0.0)
    let q = LonLat::new(i.to_double() * @math.PI / 16384.0, 0.0)
    assert_eq(p.longitude(), q.longitude())
    assert_eq(g.lonlat_to_ring(p) + 1, g.lonlat_to_ring(q))
    assert_true(p.separation(q) > 0.0)
    assert_eq(p.separation(q), q.separation(p))
    let cat = Catalog::new(g, [p, q], 2)
    assert_eq(cat.query_cone(q, 0.0, 2, 512).map(h => h.index()), [1])
  }
}

///|
test "signed polar fractions use one pixel in both units at every finer level" {
  let x = -61.973684210526315
  for y in [69.0509806793522, -69.0509806793522] {
    let a = LonLat::degrees(x, y)
    let b = LonLat::new(deg_to_rad(x), deg_to_rad(y))
    assert_eq(a.separation(b), 0.0)
    assert_eq(a.vector().components(), b.vector().components())
    for level in 9..<14 {
      let g = Grid::from_level(level)
      let cat = Catalog::new(g, [a, b], 2)
      assert_eq(cat.query_cone(a, 0.0, 2, 100).length(), 2)
      assert_eq(g.lonlat_to_nested(a), g.lonlat_to_nested(b))
      assert_eq(g.lonlat_to_ring(a), g.lonlat_to_ring(b))
      assert_eq(cat.occupied_pixels(), 1)
    }
  }
}

///|
test "a signed polar ring fraction retains identical masked and bright samples" {
  let x = -61.973684210526315
  let y = 69.0509806793522
  let a = LonLat::degrees(x, y)
  let b = LonLat::new(deg_to_rad(x), deg_to_rad(y))
  let g = Grid::new(256)
  for order in [Ring, Nested] {
    assert_eq(
      g.bilinear_interpolation_weights(a, order),
      g.bilinear_interpolation_weights(b, order),
    )
  }
  let map = ScalarMap::filled(g, Ring, Some(0.0), g.npix())
  for v in [Some(1.0e14), None] {
    let image = map.with_value(26140, v)
    assert_eq(image.interpolate_bilinear(a), image.interpolate_bilinear(b))
  }
}

///|
test "a near polar arc cannot exceed the path through the pole" {
  for sign in [-1.0, 1.0] {
    let y = sign * 89.999999999
    let pole = LonLat::degrees(0.0, sign * 90.0)
    let a = LonLat::degrees(0.0, y)
    let b = LonLat::degrees(179.8, y)
    let c = LonLat::degrees(180.0, y)
    let radius = a.separation(c)
    assert_true(a.separation(b) < radius)
    assert_eq(radius, a.separation(pole) + pole.separation(c))
    for level in 0..<14 {
      let cat = Catalog::new(Grid::from_level(level), [b, c], 2)
      assert_eq(cat.query_cone(a, radius, 2, 100).map(h => h.index()), [0, 1])
    }
  }
}

///|
test "mixed-unit sources in a cap stay inside the path via the pole" {
  let pi = 3.141592653589793
  for sign in [-1.0, 1.0] {
    let a = LonLat::degrees(0.0, sign * 89.999999998)
    let pole = LonLat::degrees(0.0, sign * 90.0)
    let lat = sign * 1.570796326742536
    let b = LonLat::new(179.999 * (pi / 180.0), lat)
    let c = LonLat::new(pi, lat)
    let limit = a.separation(pole) + pole.separation(b)
    assert_eq(a.separation(c), limit)
    assert_true(a.separation(b) < limit)
    assert_eq(a.separation(b), b.separation(a))
    let catalog = Catalog::new(Grid::new(8192), [b, c], 2)
    assert_eq(catalog.query_cone(a, limit, 2, 100).map(h => h.index()), [0, 1])
  }
}

///|
test "a mixed latitude cone subtracts before rounding polar offsets" {
  let g = Grid::new(4)
  for sign in [1.0, -1.0] {
    let a = LonLat::degrees(0.0, sign * 60.0)
    let b = LonLat::new(0.0, sign * 1.0471975511953944)
    // |pi/3 - the binary64 latitude|, evaluated with 65 decimal digits.
    let expected = 1.2033745505170246e-12
    for (u, v) in [(a, b), (b, a)] {
      let cat = Catalog::new(g, [v], 1)
      let r = u.separation(v)
      assert_true((r - expected).abs() < 1.0e-27)
      assert_eq(cat.query_cone(u, 1.203372e-12, 1, 100).length(), 0)
      assert_eq(cat.query_cone(u, r, 1, 100).length(), 1)
    }
  }
}

///|
test "a nearby raw latitude is not a reload of the thirty degree ring" {
  let a = LonLat::degrees(0.0, 30.0)
  let b = LonLat::new(0.0, 0.5235987755982943)
  let cat = Catalog::new(Grid::new(4), [b], 1)
  // Compare with pi/6, not the rounded ring or the rounded input.
  assert_true((a.separation(b) - 4.609332615103103e-15).abs() < 4.0e-30)
  assert_eq(cat.query_cone(a, 4.58e-15, 1, 100).length(), 0)
  assert_eq(cat.query_cone(a, 4.62e-15, 1, 100).length(), 1)
}

///|
test "a mixed equatorial cone retains the low word of a degree" {
  let a = LonLat::degrees(1.0, 0.0)
  let b = LonLat::new(0.017453292519890903, 0.0)
  let cat = Catalog::new(Grid::new(4), [b], 1)
  // |pi/180 - the exact binary64 longitude|.
  assert_true((a.separation(b) - 5.2392413286678615e-14).abs() < 4.0e-29)
  assert_eq(cat.query_cone(a, 5.23923e-14, 1, 100).length(), 0)
  assert_eq(cat.query_cone(a, 5.23925e-14, 1, 100).length(), 1)
}

///|
test "a closed polar cone keeps an opposite-hemisphere limiting ring" {
  let g = Grid::new(2)
  for (sign, k) in [(1.0, 5), (-1.0, 3)] {
    let pole = LonLat::degrees(0.0, sign * 90.0)
    let ring = g.ring_info(k)
    let radius = 3.141592653589793 / 2.0 - sign * ring.latitude()
    let before = (radius.reinterpret_as_int64() - 1L).reinterpret_as_double()
    let selected = g.query_disc(pole, radius, 48, 1000)
    let outside = g.query_disc(pole, before, 48, 1000)
    for j in 0..<8 {
      let i = ring.start() + j
      assert_eq(pole.separation(g.ring_center(i)), radius)
      assert_true(selected.contains(i))
      assert_false(outside.contains(i))
    }
  }
}

///|
test "a closed cone at sixty or one hundred twenty degrees keeps the exact limb" {
  let g = Grid::new(8)
  for sign in [-1.0, 1.0] {
    let a = LonLat::degrees(0.0, sign * 45.0)
    // Orthogonal meridians: the dot product is exactly +1/2 or -1/2.
    // Use the nearest binary64 to each angle and its lower neighbour.
    for
      (y, r) in [
        (sign * 45.0, 1.0471975511965979),
        (-sign * 45.0, 2.0943951023931957),
      ] {
      for x in [-90.0, 90.0] {
        let b = LonLat::degrees(x, y)
        for (u, v) in [(a, b), (b, a)] {
          assert_eq(u.separation(v), r)
          let cat = Catalog::new(g, [v], 1)
          let below = (r.reinterpret_as_int64() - 1L).reinterpret_as_double()
          assert_eq(cat.query_cone(u, below, 1, 100).length(), 0)
          assert_eq(cat.query_cone(u, r, 1, 100).length(), 1)
        }
      }
    }
  }
}

///|
test "a disc crossing zero includes both equidistant polar ring centers" {
  let g = Grid::new(8)
  for k in [7, 25] {
    let ring = g.ring_info(k)
    let i = ring.start()
    let j = i + ring.count() - 1
    let a = g.ring_center(i)
    let b = g.ring_center(j)
    let p = LonLat::degrees(0.0, a.latitude_degrees())
    for
      c in [
        p,
        LonLat::new(0.0, a.latitude()),
        LonLat::degrees(0.0, a.latitude_degrees() * 0.9921),
      ] {
      let r = c.separation(a)
      assert_eq(r, c.separation(b))
      let below = (r.reinterpret_as_int64() - 1L).reinterpret_as_double()
      for (radius, expected) in [(r, true), (below, false)] {
        let q = g.query_disc(c, radius, 768, 10000)
        let s = g.search_disc(c, radius, 768, 10000).pixels()
        for id in [i, j] {
          assert_eq(q.contains(id), expected)
          assert_eq(s.contains(g.ring_to_nested(id)), expected)
        }
      }
    }
  }
}
