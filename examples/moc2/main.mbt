///|
fn main {
  try {
    let limits = @hp.MocLimits::default()
    let visits = @hp.Moc2::from_ascii("t61/1 s29/0-2 t61/3 s28/0", limits)
    let mask = @hp.Moc2::from_ascii("t61/1-3 s29/2-3", limits)
    let hits = visits.intersection(mask, limits)
    assert_true(hits.contains(Some(2L), Some(1L)))
    assert_false(hits.contains(Some(3L), Some(1L)))
    assert_true(hits.contains(Some(3L), Some(3L)))
    let file = hits.to_fits(limits)
    let saved = @hp.Moc2::from_fits(file, limits)
    assert_true(saved.equals(hits))
    println(saved.to_ascii(limits))
  } catch {
    error => abort("MOC 2.0: \{error}")
  }
}
