///|
test "angular, ring, face and hierarchy accessors agree at the equatorial origin" {
  let g = Grid::new(1)
  let origin = LonLat::degrees(-360.0, 0.0)
  let axis = Vector::new(1.0e308, 0.0, 0.0)
  assert_eq(axis.components(), (1.0, 0.0, 0.0))
  assert_eq(g.vector_to_nested(axis), 4)
  assert_eq(g.pixel_face(4).components(), (4, 0, 0))
  assert_eq(LonLat::degrees(90.0, -90.0).latitude_degrees(), -90.0)
  let ring = g.pixel_ring(4)
  assert_eq(ring.number(), 2)
  assert_eq(ring.first_longitude(), 0.0)
  assert_eq(ring.latitude(), 0.0)
  let cell = Cell::new(g, 4)
  assert_eq(cell.pixel(), 4)
  assert_eq(cell.center(), origin)
  assert_true((cell.area() - @math.PI / 3.0).abs() < 1.0e-15)
  assert_true(
    (g.resolution() * g.resolution() - @math.PI / 3.0).abs() < 1.0e-15,
  )
  let child = Cell::new(Grid::new(2), 16)
  assert_false(child.contains(cell))
  assert_true(cell.contains(child))
  moc_expect_error(InvalidRange, () => g.ring_info(4) |> ignore)
  moc_expect_error(InvalidOrder(1), () => cell.parent(1) |> ignore)
  moc_expect_error(InvalidOrder(0), () => child.descendant_range(0) |> ignore)
  moc_expect_error(InvalidOrder(1), () => g.cover_cells([child], 1) |> ignore)
  moc_expect_error(ResourceLimit, () => g.cover_cells([cell], 0) |> ignore)
  moc_expect_error(InvalidVector, () => {
    Vector::new(0.0, @double.infinity, 1.0) |> ignore
  })
  moc_expect_error(InvalidAngle, () => {
    LonLat::new(0.0, @double.infinity) |> ignore
  })
}

///|
test "failed catalog and map operations preserve independent caller snapshots" {
  let g = Grid::new(1)
  let point = g.nested_center(4)
  let src = [point, point]
  let c = Catalog::new(g, src, 2)
  src[0] = g.nested_center(5)
  assert_eq(c.length(), 2)
  assert_eq(c.occupied_pixels(), 1)
  assert_eq(c.source(0), point)
  moc_expect_error(InvalidRange, () => c.source(2) |> ignore)
  moc_expect_error(ResourceLimit, () => Catalog::new(g, src, 1) |> ignore)
  moc_expect_error(ResourceLimit, () => c.pixel_sources(4, 1) |> ignore)
  moc_expect_error(ResourceLimit, () => c.count_map(11) |> ignore)
  moc_expect_error(ResourceLimit, () => {
    c.bin_values([None, None], [1.0, 1.0], 11) |> ignore
  })
  moc_expect_error(InvalidData, () => {
    c.bin_values([Some(1.0), Some(@double.infinity)], [1.0, 1.0], 12) |> ignore
  })
  assert_eq(c.pixel_sources(4, 2).length(), 2)
  let stats = c.bin_values([Some(4.0), Some(8.0)], [1.0, 3.0], 12)
  assert_eq(stats.means().get(4), Some(7.0))
  let values = stats.sums().values()
  let m = ScalarMap::new(g, Nested, values, 12)
  values[4] = Some(@double.infinity)
  assert_eq(m.grid(), g)
  moc_expect_error(ResourceLimit, () => {
    ScalarMap::new(g, Nested, values, 11) |> ignore
  })
  moc_expect_error(InvalidData, () => {
    ScalarMap::new(g, Nested, values, 12) |> ignore
  })
  moc_expect_error(InvalidData, () => {
    ScalarMap::new(g, Nested, [], 12) |> ignore
  })
  moc_expect_error(InvalidData, () => {
    m.with_value(4, Some(@double.infinity)) |> ignore
  })
  let n = g.cover_cells([Cell::new(g, 4)], 1)
  let r = n.reorder(Ring, 1)
  assert_eq(r.ordering(), Ring)
  assert_eq(r.reorder(Ring, 1).ranges(), r.ranges())
  moc_expect_error(IncompatibleGrid, () => r.compact_cells(1) |> ignore)
  moc_expect_error(IncompatibleGrid, () => m.masked(r) |> ignore)
  moc_expect_error(IncompatibleGrid, () => m.coalesce(m.reorder(Ring)) |> ignore)
  assert_eq(m.get(4), Some(28.0))
  let clone = m.resample(g, Mean, 12)
  let exported = clone.values()
  exported[4] = None
  assert_eq(clone.masked(n).summary().unwrap().sum(), 28.0)
  assert_eq(m.values(), stats.sums().values())
}

///|
test "dimension errors, invalid indices and exhausted budgets never change a MOC" {
  let l = MocLimits::default()
  let s = Moc2::from_ascii("29/1", l)
  let t = Moc2::from_ascii("t61/1", l)
  assert_eq(t.space_order(), None)
  assert_eq(s.time_order(), None)
  moc_expect_error(InvalidData, () => t.contains(Some(0L), Some(1L)) |> ignore)
  moc_expect_error(InvalidData, () => s.contains(None, None) |> ignore)
  moc_expect_error(InvalidRange, () => {
    t.contains(None, Some(4611686018427387904L)) |> ignore
  })
  moc_expect_error(InvalidRange, () => s.contains(Some(-1L), None) |> ignore)
  let empty = MocLimits::new(0, 0, 0)
  moc_expect_error(ResourceLimit, () => Moc2::from_json("{}", empty) |> ignore)
  moc_expect_error(ResourceLimit, () => Moc2::from_ascii("0/", empty) |> ignore)
  moc_expect_error(InvalidData, () => {
    Moc2::from_ascii("s0/0", l, temporal=true) |> ignore
  })
  moc_expect_error(InvalidData, () => {
    Moc2::from_json("{\"s\":{}}", l, temporal=true) |> ignore
  })
  moc_expect_error(InvalidData, () => {
    Moc2::from_json("{\"29\":[1,1]}", l) |> ignore
  })
  moc_expect_error(InvalidData, () => {
    Moc2::from_json("{\"0\":[0]}X", l) |> ignore
  })
  moc_expect_error(InvalidData, () => Moc2::from_fits(b"short", l) |> ignore)
  assert_true(t.contains(None, Some(1L)))
  assert_true(s.contains(Some(1L), None))
}
