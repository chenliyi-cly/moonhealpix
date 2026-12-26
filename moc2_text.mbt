///|
/// Decimal index parser shared by ASCII, JSON and FITS header integers.
/// Never pass a cell number through a floating-point JSON representation.
fn MocReader::wide(self : MocReader, json : Bool) -> Int64 raise HealpixError {
  let start = self.pos
  let mut n = 0L
  while self.peek() >= 48 && self.peek() <= 57 {
    if json && self.pos > start && self.text.at(start).to_int() == 48 {
      raise InvalidData
    }
    let d = (self.peek() - 48).to_int64()
    if n > (9223372036854775807L - d) / 10L {
      raise InvalidData
    }
    n = n * 10L + d
    self.pos += 1
  }
  if start == self.pos {
    raise InvalidData
  }
  n
}

///|
fn axis_add(
  out : Array[Span64],
  time : Bool,
  order : Int32,
  lo : Int64,
  hi : Int64,
  budget : MocBudget,
) -> Unit raise HealpixError {
  let unit = axis_unit(time, order)
  if lo < 0L || hi < lo || hi >= axis_end(time) / unit {
    raise InvalidRange
  }
  budget.take(1)
  out.push({ lo: lo * unit, hi: (hi + 1L) * unit, })
}

///|
fn MocReader::ascii_axis(
  r : MocReader,
  time : Bool,
  b : MocBudget,
) -> (Int32, Array[Span64]) raise HealpixError {
  r.space(false) |> ignore
  let spans = []
  let mut order = -1
  let mut last = -1L
  while true {
    let n = r.wide(false)
    let lo = if r.peek() == 47 {
      if n > 61L || n < order.to_int64() {
        raise InvalidData
      }
      if n.to_int() != order {
        last = -1L
      }
      order = n.to_int()
      axis_unit(time, order) |> ignore
      r.pos += 1
      let gap = r.space(false)
      // A trailing order after actual cells is part of the axis. The
      // following axis tag is self-delimiting (IVOA MOC 2.0, 4.3.2).
      // Keep requiring separation for the empty paired metadata extension.
      if r.peek() == -1 ||
        ((gap || !spans.is_empty()) && (r.peek() == 115 || r.peek() == 116)) {
        break
      }
      r.wide(false)
    } else {
      if order < 0 {
        raise InvalidData
      }
      n
    }
    let hi = if r.peek() == 45 {
      r.pos += 1
      r.wide(false)
    } else {
      lo
    }
    if lo <= last {
      raise InvalidData
    }
    axis_add(spans, time, order, lo, hi, b)
    last = hi
    let sep = r.space(false)
    if r.peek() == -1 || r.peek() == 115 || r.peek() == 116 {
      break
    }
    if !sep {
      raise InvalidData
    }
  }
  (order, axis_normalize(spans))
}

///|
/// Bare text defaults to space. Set temporal=true for unprefixed TMOC.
pub fn Moc2::from_ascii(
  text : String,
  limits : MocLimits,
  temporal~ : Bool = false,
) -> Moc2 raise HealpixError {
  if text.length() > limits.max_chars {
    raise ResourceLimit
  }
  let b = moc_budget(limits)
  let r : MocReader = { text, pos: 0, }
  r.space(false) |> ignore
  let tagged = r.peek() == 116
  if tagged || r.peek() == 115 {
    if temporal && !tagged {
      raise InvalidData
    }
    r.pos += 1
  }
  let (first, values) = r.ascii_axis(tagged || temporal, b)
  if r.peek() == -1 {
    return axis_only(tagged || temporal, first, values)
  }
  if !tagged || temporal {
    raise InvalidData
  }
  let rows = []
  let mut so = -1
  let mut to = first
  let mut times = values
  while true {
    r.expect(115)
    let (order, sky) = r.ascii_axis(false, b)
    so = so.max(order)
    slice_group(rows, times, sky, b)
    if r.peek() == -1 {
      break
    }
    if times.is_empty() {
      raise InvalidData
    }
    r.expect(116)
    let (ord, next) = r.ascii_axis(true, b)
    to = to.max(ord)
    times = next
  }
  { so, time: to, rows, }
}

///|
fn MocReader::punct(r : MocReader, code : Int32) -> Unit raise HealpixError {
  r.space(true) |> ignore
  r.expect(code)
  r.space(true) |> ignore
}

///|
fn MocReader::json_axis(
  r : MocReader,
  time : Bool,
  b : MocBudget,
) -> (Int32, Array[Span64]) raise HealpixError {
  r.punct(123)
  let seen = Array::make(62, false)
  let spans = []
  let mut order = 0
  if r.peek() != 125 {
    while true {
      let k = r.key()
      axis_unit(time, k) |> ignore
      if seen[k] {
        raise InvalidData
      }
      seen[k] = true
      order = order.max(k)
      r.punct(58)
      r.punct(91)
      let mut last = -1L
      if r.peek() != 93 {
        while true {
          let n = r.wide(true)
          if n <= last {
            raise InvalidData
          }
          axis_add(spans, time, k, n, n, b)
          last = n
          r.space(true) |> ignore
          if r.peek() == 93 {
            break
          }
          r.punct(44)
        }
      }
      r.punct(93)
      if r.peek() == 125 {
        break
      }
      r.punct(44)
    }
  }
  r.punct(125)
  (order, axis_normalize(spans))
}

///|
fn MocReader::dimension(r : MocReader) -> Bool raise HealpixError {
  let k = r.key(temporal=true)
  if k >= 0 {
    raise InvalidData
  }
  r.punct(58)
  k == -2
}

///|
/// Appendix F, including paired objects and alternating dimension wrappers.
pub fn Moc2::from_json(
  text : String,
  limits : MocLimits,
  temporal~ : Bool = false,
) -> Moc2 raise HealpixError {
  if text.length() > limits.max_chars {
    raise ResourceLimit
  }
  let r : MocReader = { text, pos: 0, }
  let b = moc_budget(limits)
  r.space(true) |> ignore
  if r.peek() != 91 {
    let start = r.pos
    r.punct(123)
    let wrapped = r.peek() != 125 && r.key(temporal=true) < 0
    r.pos = start
    let time = if wrapped {
      r.punct(123)
      r.dimension()
    } else {
      temporal
    }
    if temporal && !time {
      raise InvalidData
    }
    let (o, spans) = r.json_axis(time, b)
    if wrapped {
      r.punct(125)
    }
    if r.peek() != -1 {
      raise InvalidData
    }
    return axis_only(time, o, spans)
  }
  if temporal {
    raise InvalidData
  }
  r.punct(91)
  let rows = []
  let mut so = 0
  let mut to = 0
  while true {
    r.punct(123)
    let time = r.dimension()
    let (oa, a) = r.json_axis(time, b)
    if r.peek() == 125 {
      if !time {
        raise InvalidData
      }
      r.punct(125)
      r.punct(44)
      r.punct(123)
    } else {
      r.punct(44)
    }
    if r.dimension() == time {
      raise InvalidData
    }
    let (ob, other) = r.json_axis(!time, b)
    r.punct(125)
    so = so.max(if time { ob } else { oa })
    to = to.max(if time { oa } else { ob })
    if time {
      slice_group(rows, a, other, b)
    } else {
      slice_group(rows, other, a, b)
    }
    if r.peek() == 93 {
      break
    }
    if a.is_empty() {
      raise InvalidData
    }
    r.punct(44)
  }
  r.punct(93)
  if r.peek() != -1 {
    raise InvalidData
  }
  { so, time: to, rows, }
}

///|
fn MocWriter::axis(
  w : MocWriter,
  spans : Array[Span64],
  time : Bool,
  order : Int32,
  json : Bool,
  b : MocBudget,
) -> Int32 raise HealpixError {
  let cells = axis_cells(spans, time, b)
  if json {
    w.append("{")
  }
  let mut i = 0
  let mut last = -1
  while i < cells.length() {
    // One JSON index or one inclusive ASCII range on re-entry.
    b.take(1)
    let c = cells[i]
    if c.order != last {
      if i > 0 {
        w.append(if json { "]," } else { " " })
      }
      last = c.order
      w.append(if json { "\"\{last}\":[" } else { "\{last}/" })
    } else {
      w.append(if json { "," } else { " " })
    }
    w.append(c.index.to_string())
    i += 1
    if !json {
      let mut end = c.index
      while i < cells.length() &&
            cells[i].order == last &&
            cells[i].index == end + 1L {
        end += 1L
        i += 1
      }
      if end != c.index {
        w.append("-\{end}")
      }
    }
  }
  if last >= 0 && json {
    w.append("]")
  }
  if last < order {
    if last >= 0 {
      w.append(if json { "," } else { " " })
    }
    w.append(if json { "\"\{order}\":[]" } else { "\{order}/" })
  }
  if json {
    w.append("}")
  }
  last
}

///|
fn Moc2::text(
  self : Moc2,
  limits : MocLimits,
  json : Bool,
) -> String raise HealpixError {
  let w : MocWriter = {
    builder: StringBuilder(),
    size: 0,
    limit: limits.max_chars,
  }
  let b = moc_budget(limits)
  if !self.paired() {
    let time = self.so < 0
    if time {
      w.append(if json { "{\"t\":" } else { "t" })
    }
    w.axis(self.single(), time, self.so.max(self.time), json, b) |> ignore
    if time && json {
      w.append("}")
    }
  } else {
    if json {
      w.append("[")
    }
    let mut i = 0
    let mut deepest_t = -1
    let mut deepest_s = -1
    // In a nonempty STMOC, append missing depth markers to actual axes
    // (MOC 2.0 section 4.3.2). Only an empty map needs the empty pair.
    while true {
      if i > 0 {
        w.append(if json { "," } else { " " })
      }
      let times : Array[Span64] = []
      let sky = if self.rows.is_empty() {
        []
      } else {
        let spans = self.rows[i].spans
        let end = self.group_end(i)
        b.associations(end - i, spans.length())
        while i < end {
          times.push({ lo: self.rows[i].start, hi: self.rows[i].stop, })
          i += 1
        }
        spans
      }
      let last = i == self.rows.length()
      let to = if last && deepest_t < self.time { self.time } else { -1 }
      let so = if last && deepest_s < self.so { self.so } else { -1 }
      w.append(if json { "{\"t\":" } else { "t" })
      deepest_t = deepest_t.max(w.axis(times, true, to, json, b))
      w.append(if json { ",\"s\":" } else { " s" })
      deepest_s = deepest_s.max(w.axis(sky, false, so, json, b))
      if json {
        w.append("}")
      }
      if last {
        break
      }
    }
    if json {
      w.append("]")
    }
  }
  w.builder.to_string()
}

///|
pub fn Moc2::to_ascii(
  self : Moc2,
  limits : MocLimits,
) -> String raise HealpixError {
  self.text(limits, false)
}

///|
pub fn Moc2::to_json(
  self : Moc2,
  limits : MocLimits,
) -> String raise HealpixError {
  self.text(limits, true)
}
