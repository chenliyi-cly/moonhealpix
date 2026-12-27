///|
test "angles wrap and vectors normalize without overflow" {
  let a = LonLat::degrees(-30.0, 45.0)
  assert_true((a.longitude_degrees() - 330.0).abs() < 1.0e-12)
  assert_true(a.separation(a.vector().lonlat()) < 1.0e-14)
  let v = Vector::new(1.0e300, 1.0e300, 0.0)
  assert_true((v.lonlat().longitude_degrees() - 45.0).abs() < 1.0e-12)
  assert_true(
    try {
      Vector::new(0.0, 0.0, 0.0) |> ignore
      false
    } catch {
      _ => true
    },
  )
  assert_true(
    try {
      LonLat::degrees(0.0, 91.0) |> ignore
      false
    } catch {
      _ => true
    },
  )
  let b = LonLat::degrees(150.0, -45.0)
  assert_true((a.separation(b) - @math.PI).abs() < 1.0e-14)
}

///|
test "equal directions use one vector but keep the original round-trip" {
  for lon in [-0.5, 225.0, 359.9, 292.5, 180.0, 181.5] {
    let p = LonLat::degrees(lon, 12.1)
    let q = LonLat::new(p.longitude(), p.latitude())
    assert_true(p == q)
    assert_eq(p.vector().components(), q.vector().components())
    assert_eq(p.vector().separation(q.vector()), 0.0)
    assert_true(p.vector().lonlat() == p)
    assert_true(q.vector().lonlat() == q)
  }
  let g = Grid::new(8)
  let p = g.ring_center(88)
  let q = LonLat::degrees(p.longitude_degrees(), p.latitude_degrees())
  assert_eq(p.vector().components(), q.vector().components())
  assert_true(q.vector().lonlat() == q)
}
