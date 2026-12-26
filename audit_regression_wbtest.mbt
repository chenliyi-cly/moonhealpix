///|
test "audit variance does not depend on a negligible outlier as origin" {
  let p = LonLat::degrees(10.0, 0.0)
  let c = Catalog::new(Grid::new(1), [p, p, p], 3)
  for sign in [1.0, -1.0] {
    for tiny in [0.0, 1.0e-50, 1.0e-120] {
      let v = [
        Some(sign),
        Some(sign * 10000000000000002.0),
        Some(sign * 10000000000000004.0),
      ]
      let m = c.bin_values(v, [tiny, 1.0, 1.0], 12)
      assert_eq(m.variances().sample(p), Some(1.0))
    }
  }
}

///|
test "audit weighted mean and total agree after strong cancellation" {
  let p = LonLat::degrees(0.0, 0.0)
  let c = Catalog::new(Grid::new(1), [p, p, p], 3)
  for r in [0.001, -0.001, 0.0001, -0.0001] {
    let b = c.bin_values(
      [Some(-1.0e12), Some(r), Some(4.9e13)],
      [49.0, 1.0, 1.0],
      12,
    )
    assert_eq(b.sums().sample(p), Some(r))
    assert_eq(b.means().sample(p), Some(r / 51.0))
  }
}

///|
test "audit degree boxes are half open at both sides of the seam" {
  for i = -360; i < 360; i = i + 1 {
    let west = i.to_double()
    let box = LonLatBox::degrees(west, 1.0, -30.0, 30.0)
    assert_true(box.contains(LonLat::degrees(west, -30.0)))
    assert_true(!box.contains(LonLat::degrees(west + 1.0, 30.0)))
  }
}

///|
test "audit disjoint longitude partitions select each sky center once" {
  for n in [1, 2, 8] {
    let g = Grid::new(n)
    for step in [1, 5, 15, 30, 45, 90] {
      let counts = Array::make(g.npix(), 0)
      for i = 0; i < 360; i = i + step {
        let box = LonLatBox::degrees(
          i.to_double(),
          step.to_double(),
          -90.0,
          90.0,
        )
        let hits = g.query_box(box, g.npix(), 2000)
        for p in hits.pixels(g.npix()) {
          counts[p] += 1
        }
      }
      assert_true(counts.all(n => n == 1))
    }
  }
}

///|
test "audit small triangles survive rotation winding and the seam" {
  for size in [0.1, 0.01, 0.001, 0.000001] {
    for i = 0; i < 360; i = i + 1 {
      let x = i.to_double()
      let a = LonLat::degrees(x, 30.0)
      let b = LonLat::degrees(x + size, 30.0)
      let c = LonLat::degrees(x, 30.0 + size)
      for vs in [[a, b, c], [c, b, a]] {
        let poly = SphericalPolygon::new(vs, 3)
        for vertex in vs {
          assert_true(poly.contains(vertex))
        }
        assert_true(
          poly.contains(LonLat::degrees(x + size / 3.0, 30.0 + size / 3.0)),
        )
        assert_true(!poly.contains(LonLat::degrees(x - size, 30.0)))
      }
    }
  }
}

///|
test "audit zero radius contains the same center across orderings" {
  for n in [1, 2, 4, 8, 16] {
    let g = Grid::new(n)
    for i = 0; i < g.npix(); i = i + 1 {
      let center = g.nested_center(i)
      let ring = g.nested_to_ring(i)
      assert_eq(center, g.ring_center(ring))
      assert_eq(center, g.pixel_position(i, 0.5, 0.5))
      assert_eq(g.query_disc(center, 0.0, 1, 10000).pixels(1), [ring])
      assert_eq(g.search_disc(center, 0.0, 1, 10000).pixels().pixels(1), [i])
    }
  }
}

///|
test "audit zero cone handles equivalent longitudes and distinct tiny offsets" {
  let g = Grid::new(4)
  for i = -360; i < 0; i = i + 1 {
    let a = LonLat::degrees(i.to_double(), 0.0)
    let b = LonLat::degrees(i.to_double() + 360.0, 0.0)
    assert_eq(Catalog::new(g, [a], 1).query_cone(b, 0.0, 1, 8).length(), 1)
  }
  let zero = LonLat::new(0.0, 0.0)
  assert_true(LonLat::degrees(-1.0e-15, 0.0).longitude() < 2.0 * @math.PI)
  let tiny = LonLat::new(1.0e-180, 0.0)
  assert_true(tiny.separation(zero) > 0.0)
  assert_eq(Catalog::new(g, [tiny], 1).query_cone(zero, 0.0, 1, 8).length(), 0)
}

///|
test "audit public snapshots cannot mutate a spatial index or map" {
  let grid = Grid::new(1)
  let a = LonLat::degrees(0.0, 0.0)
  let b = LonLat::degrees(180.0, 0.0)
  let sources = [a, b]
  let c = Catalog::new(grid, sources, 2)
  sources[0] = b
  assert_eq(c.source(0), a)
  let search = c.search_cone(a, 0.0, 2, 16)
  let hits = search.hits()
  hits.clear()
  assert_eq(search.hits().length(), 1)
  let values = Array::make(12, Some(2.0))
  let m = ScalarMap::new(grid, Nested, values, 12)
  values[0] = None
  let view = m.values()
  view[0] = Some(17.0)
  assert_eq(m.get(0), Some(2.0))
  let spans = [PixelRange::new(grid, 1, 4)]
  let ps = PixelSet::new(grid, Ring, spans)
  spans.clear()
  ps.ranges().clear()
  assert_eq(ps.pixels(3), [1, 2, 3])
  let vs = [a, LonLat::degrees(1.0, 0.0), LonLat::degrees(0.0, 1.0)]
  let poly = SphericalPolygon::new(vs, 3)
  vs.clear()
  poly.vertices().clear()
  assert_eq(poly.vertices().length(), 3)
  assert_true(poly.contains(a))
}

///|
test "audit compute the east endpoint before wrapping fractional and multi-turn longitudes" {
  for
    x in [-1080.0, -1079.9, -359.9, -12.1, -0.1, 0.0, 0.1, 359.9, 721.1, 980.9] {
    for w in [0.01, 0.1, 0.2, 1.0, 5.5, 87.6, 179.0, 359.0] {
      let b = LonLatBox::degrees(x, w, -20.0, 20.0)
      assert_true(b.contains(LonLat::degrees(x, -20.0)))
      assert_true(!b.contains(LonLat::degrees(x + w, 20.0)))
    }
  }
  for x in [-18.8, -12.9, -6.2, -1.1, -0.1, 0.0, 0.1, 6.2, 12.9, 18.8] {
    for w in [0.01, 0.1, 0.2, 1.0, 3.0, 5.5, 6.281] {
      let b = LonLatBox::new(x, w, -1.0, 1.0)
      assert_true(b.contains(LonLat::new(x, -1.0)))
      assert_true(!b.contains(LonLat::new(x + w, 1.0)))
    }
  }
  // Even when adding the width to the raw input loses it entirely, a
  // nonempty interval must not collapse to just its west endpoint.
  for x in [1.0e30, -1.0e30] {
    let box = LonLatBox::degrees(x, 10.0, -20.0, 20.0)
    let base = x % 360.0
    assert_true(box.contains(LonLat::degrees(base + 5.0, 0.0)))
    assert_true(!box.contains(LonLat::degrees(base + 10.0, 0.0)))
    let rad = LonLatBox::new(x, 0.5, -1.0, 1.0)
    // High-precision reduction by true 2*pi, not the rounded binary64
    // period whose accumulated phase error is macroscopic at 1e30.
    let start = if x > 0.0 { 3.1322610492283265 } else { 3.1509242579512597 }
    assert_true(rad.contains(LonLat::new(start + 0.25, 0.0)))
    assert_true(!rad.contains(LonLat::new(start + 0.5, 0.0)))
  }
}

///|
test "audit rounding near a subnormal or normal midpoint is ties to even" {
  let p = LonLat::degrees(0.0, 0.0)
  let c = Catalog::new(Grid::new(1), [p, p], 2)
  for
    bits in [
      0L, 1L, 2L, 0x000fffffffffffffL, 0x3ff0000000000000L, 0x3ff0000000000001L,
    ] {
    let x = bits.reinterpret_as_double()
    let y = (bits + 1L).reinterpret_as_double()
    let stats = c.bin_values([Some(x), Some(y)], [0.5, 0.5], 12)
    let expected = if (bits & 1L) == 0L { x } else { y }
    assert_eq(stats.sums().sample(p), Some(expected))
    assert_eq(stats.means().sample(p), Some(expected))
  }
}

///|
test "audit hierarchical reductions preserve a residual across three scales" {
  let fine = Grid::new(4)
  let coarse = Grid::new(1)
  for residual in [1.0, -1.0] {
    let vs : Array[Double?] = Array::make(fine.npix(), None)
    for i, v in [1.0e100, 1.0e50, residual, -1.0e100, -1.0e50] {
      vs[i] = Some(v)
    }
    let input = ScalarMap::new(fine, Nested, vs, fine.npix())
    for order in [Ring, Nested] {
      let map = input.reorder(order)
      let sum = map.resample(coarse, Sum, 12).reorder(Nested)
      let mean = map.resample(coarse, Mean, 12).reorder(Nested)
      assert_eq(sum.get(0), Some(residual))
      assert_eq(mean.get(0), Some(residual / 5.0))
      assert_eq(sum.get(1), None)
    }
  }
}

///|
test "audit compact STMOC preserves trailing resolution across both axis changes" {
  let l = MocLimits::default()
  for
    (compact, spaced) in [
      ("t60/1 61/s29/2", "t60/1 61/ s29/2"),
      ("t61/1s28/0 29/t61/4s29/7", "t61/1 s28/0 29/ t61/4 s29/7"),
      ("t59/0-1\r\n61/s28/0 29/t61/8s29/7", "t59/0-1 61/ s28/0 29/ t61/8 s29/7"),
    ] {
    let m = Moc2::from_ascii(compact, l)
    assert_true(m.equals(Moc2::from_ascii(spaced, l)))
    assert_eq(m.time_order(), Some(61))
    assert_eq(m.space_order(), Some(29))
    assert_true(Moc2::from_fits(m.to_fits(l), l).equals(m))
  }
  let m = Moc2::from_ascii("t60/1 61/s29/2", l)
  assert_true(m.contains(Some(2L), Some(3L)))
  assert_false(m.contains(Some(2L), Some(4L)))
  for text in ["t61/s29/", "t60/1 61/t61/3", "t60/1 61/s29/", "s28/0 29/t61/0"] {
    assert_true(
      try {
        Moc2::from_ascii(text, l) |> ignore
        false
      } catch {
        _ => true
      },
    )
  }
}

///|
test "audit closed discs include near-pole interior centers on both hemispheres" {
  let g = Grid::new(64)
  let r = 0.9350850413935892
  for sign in [1.0, -1.0] {
    let q = LonLat::new(0.0, sign * 1.5707963267948912)
    let selected = g.query_disc(q, r, g.npix(), g.npix() * 2)
    if sign > 0.0 {
      assert_true(q.separation(g.ring_center(9861)) <= r)
      assert_true(selected.contains(9861))
    }
    for i = 0; i < g.npix(); i = i + 1 {
      assert_eq(selected.contains(i), q.separation(g.ring_center(i)) <= r)
    }
  }
}

///|
test "audit polar means survive cancellation and arbitrary stencil order" {
  for n in [1, 4] {
    let g = Grid::new(n)
    let data : Array[Double?] = Array::make(g.npix(), None)
    for i, value in [1.0e16, 1.0, -1.0e16, 1.0] {
      data[i] = Some(value)
      data[g.npix() - 1 - i] = Some(value)
    }
    let m = ScalarMap::new(g, Ring, data, g.npix())
    for layer in [m, m.reorder(Nested)] {
      for lat in [90.0, -90.0] {
        for lon in [0.0, 27.0, 90.0, 135.0, 270.0, 359.99] {
          assert_eq(
            layer.interpolate_bilinear(LonLat::degrees(lon, lat)),
            Some(0.5),
          )
        }
      }
    }
  }
}

///|
test "audit bilinear sampling preserves extreme finite constant fields" {
  let g = Grid::new(2)
  for
    v in [
      1L.reinterpret_as_double(),
      1.7976931348623157e308,
      -1.7976931348623157e308,
    ] {
    let m = ScalarMap::filled(g, Ring, Some(v), g.npix())
    for lat in [90.0, -89.5, -52.0, 26.74, 0.0] {
      assert_eq(m.interpolate_bilinear(LonLat::degrees(14.2, lat)), Some(v))
    }
  }
}

///|
test "audit multi-turn box membership uses the requested width not a rounded increment" {
  let g = Grid::new(16)
  for x in [288230376151711744.0, -288230376151711744.0] {
    for
      (b, canonical) in [
        (
          LonLatBox::degrees(x, 96.0, -90.0, 90.0),
          LonLatBox::degrees(x % 360.0, 96.0, -90.0, 90.0),
        ),
        (
          LonLatBox::new(x / 64.0, 1.375, -1.4, 1.4),
          LonLatBox::new(
            if x > 0.0 {
              2.07777121530127
            } else {
              4.205414091878317
            },
            1.375,
            -1.4,
            1.4,
          ),
        ),
      ] {
      let q = g.query_box(b, g.npix(), 2 * g.npix())
      for i = 0; i < g.npix(); i = i + 1 {
        let p = g.ring_center(i)
        assert_eq(q.contains(i), b.contains(p))
        assert_eq(b.contains(p), canonical.contains(p))
      }
    }
  }
}
