///|
test "STMOC intersection reuses a pair of footprints across 224 time gaps" {
  let l = MocLimits::default()
  let times = Array::makei(224, i => (2 * i).to_string()).join(" ")
  let sky = Array::makei(224, i => (2 * i).to_string()).join(" ")
  let shifted = Array::makei(224, i => (2 * i + 2).to_string()).join(" ")
  let a = Moc2::from_ascii("t61/\{times} s29/\{sky}", l)
  let b = Moc2::from_ascii("t61/\{times} s29/\{shifted}", l)
  let expected = Array::makei(223, i => (2 * i + 2).to_string()).join(" ")
  let common = Moc2::from_ascii("t61/\{times} s29/\{expected}", l)
  assert_true(a.intersection(b, l).equals(common))
  // Sharing the result must not bypass the logical time x sky budget.
  moc_expect_error(ResourceLimit, () => {
    a.intersection(b, MocLimits::new(1000, 0, 0)) |> ignore
  })
}

///|
test "STMOC disjoint times skip spatial scans but still charge the sweep" {
  let l = MocLimits::default()
  let sky = Array::makei(128, i => (2 * i).to_string()).join(" ")
  let a = Moc2::from_ascii("t61/0 2 4 s29/\{sky}", l)
  let b = Moc2::from_ascii("t61/1 3 5 s29/\{sky}", l)
  let empty = Moc2::from_ascii("t61/ s29/", l)
  let small = MocLimits::new(10, 0, 0)
  assert_true(a.intersection(b, small).equals(empty))
  assert_true(empty.intersection(a, small).equals(empty))
  moc_expect_error(ResourceLimit, () => {
    a.intersection(b, MocLimits::new(1, 0, 0)) |> ignore
  })
}

///|
test "STMOC coarsens 444 distinct observations in one time bin" {
  let l = MocLimits::default()
  let text = Array::makei(444, i => "t61/\{i} s29/\{2 * (443 - i)}").join(" ")
  let fine = Moc2::from_ascii(text, l)
  let empty = Moc2::from_ascii("t52/ s29/", l)
  let sky = Array::makei(444, i => (2 * i).to_string()).join(" ")
  let expected = Moc2::from_ascii("t52/0 s29/\{sky}", l)
  assert_true(fine.union(empty, l).equals(expected))
  moc_expect_error(ResourceLimit, () => {
    fine.union(empty, MocLimits::new(443, 0, 0)) |> ignore
  })
}

///|
test "STMOC straddling observation contributes to two shared bins and its interior" {
  let l = MocLimits::default()
  let fine = Moc2::from_ascii(
    "t61/0-4 s29/8 t61/5-12 s29/0 t61/13-14 20-23 s29/5", l,
  )
  let window = Moc2::from_ascii("t59/0-5 s28/0-2", l)
  let expected = Moc2::from_ascii(
    "t59/0 s28/2 t59/1 s28/0 2 t59/2 s28/0 t59/3 s28/0-1 t59/5 s28/1", l,
  )
  assert_true(fine.intersection(window, l).equals(expected))
  assert_true(window.intersection(fine, l).equals(expected))
}
