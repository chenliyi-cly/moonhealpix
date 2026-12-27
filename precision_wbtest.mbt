///|
test "a polar center and its reloads keep identical cone boundaries and tie order" {
  for
    (n, i, x, y) in [
      (16, 220, 6.136363636363637, 0.0),
      (32, 1956, 280.16696068548384, 43.40685848693697),
    ] {
    let g = Grid::new(n)
    let a = g.ring_center(i)
    let b = LonLat::degrees(a.longitude_degrees(), a.latitude_degrees())
    let c = LonLat::new(a.longitude(), a.latitude())
    let p = LonLat::degrees(x, y)
    let cat = Catalog::new(g, [a, b, c], 3)
    for q in [a, b, c] {
      assert_eq(a, q)
      assert_eq(a.separation(p), p.separation(q))
      assert_eq(cat.query_cone(p, p.separation(q), 3, 32).map(h => h.index()), [
        0, 1, 2,
      ])
    }
    assert_eq(cat.query_cone(p, @math.PI, 3, 32).map(h => h.index()), [0, 1, 2])
  }
}

///|
test "increasing western longitude crosses a fractional polar knot only once" {
  let g = Grid::new(16)
  let field = ScalarMap::filled(g, Ring, Some(1.0), g.npix()).with_value(
    358,
    None,
  )
  let knot = g.ring_center(359).longitude_degrees() - 360.0
  let mut seen_west = false
  let mut seen_east = false
  for offset in -24..<25 {
    let x = (knot.reinterpret_as_int64() - offset.to_int64()).reinterpret_as_double()
    let p = LonLat::degrees(x, 51.0)
    let (pixels, _) = g.bilinear_interpolation_weights(p, Ring)
    if pixels[1] == 358 {
      assert_false(seen_east)
      seen_west = true
      assert_eq(field.interpolate_bilinear(p), None)
    } else {
      assert_eq(pixels[1], 360)
      assert_true(field.interpolate_bilinear(p) is Some(_))
      seen_east = true
    }
  }
  assert_true(seen_west)
  assert_true(seen_east)
}

///|
test "adjacent raw radians cross the oblique belt edge only once" {
  let g = Grid::new(4)
  // Independent high-precision evaluation of 4 * (t + 1/2 +/- 3 sin(lat)/4).
  for
    (x, expected) in [
      (-1.1287468839278696, 53),
      (-1.1287468839278694, 69),
      (-1.1287468839278691, 69),
      (-1.1287468839278690, 69),
    ] {
    let p = LonLat::new(x, 0.38463757905271734)
    assert_eq(g.index(p, Ring), expected)
    assert_eq(g.index(p, Nested), g.ring_to_nested(expected))
  }
}

///|
test "FITS realized clocks cannot replace spatial RANGE or NUNIQ indices" {
  let l = MocLimits::default()
  let m = Moc2::from_ascii("29/1", l)
  for uniq in [true, false] {
    let data = m.to_fits(l, nuniq=uniq)
    for key in ["TCTYP1", "TCTY1"] {
      for value in ["'UTC(NIST)'", "'TT(TAI)'", "'TT(BIPM08)'", "'utc(nist)'"] {
        let axis = moc2_card(data, 15, key, value)
        moc2_reject(() => Moc2::from_fits(axis, l))
      }
    }
    let stamp = moc2_card(data, 15, "TIMESYS", "'UTC(NIST)'")
    assert_true(Moc2::from_fits(stamp, l).equals(m))
  }
}
