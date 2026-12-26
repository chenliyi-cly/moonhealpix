///|
/// FITS 4.0 cards, blocks and network byte order for IVOA MOC 2.0 §§4–6.
fn fits_card(out : Array[Byte], key : String, value : String) -> Unit {
  let prefix = key + String::make(8 - key.length(), ' ')
  let card = if key == "END" {
    prefix
  } else if value.has_prefix("'") {
    prefix + "= " + value
  } else {
    prefix + "= " + String::make(20 - value.length(), ' ') + value
  }
  for i = 0; i < 80; i = i + 1 {
    out.push(if i < card.length() { card.at(i).to_int().to_byte() } else { 32 })
  }
}

///|
fn fits_end(out : Array[Byte]) -> Unit {
  fits_card(out, "END", "")
  while out.length() % 2880 != 0 {
    out.push(32)
  }
}

///|
fn fits_words(
  words : Array[Int64],
  lo : Int64,
  hi : Int64,
  flag : Bool,
  b : MocBudget,
) -> Unit raise HealpixError {
  b.take(1)
  let mask = if flag { 1L << 63 } else { 0L }
  words.push(lo | mask)
  words.push(hi | mask)
}

///|
/// Write a null primary HDU and a single-column BINTABLE.
/// RANGE for every dimension, or NUNIQ for spatial coverage only.
pub fn Moc2::to_fits(
  self : Moc2,
  limits : MocLimits,
  nuniq~ : Bool = false,
) -> Bytes raise HealpixError {
  let b = moc_budget(limits)
  let words : Array[Int64] = []
  let narrow = nuniq && self.so < 14
  if nuniq {
    if self.time >= 0 {
      raise InvalidData
    }
    for c in axis_cells(self.single(), false, b) {
      b.take(1)
      words.push((4L << (2 * c.order)) + c.index)
    }
  } else if self.paired() {
    let mut i = 0
    while i < self.rows.length() {
      let end = self.group_end(i)
      let sky = self.rows[i].spans
      b.associations(end - i, sky.length())
      while i < end {
        let row = self.rows[i]
        fits_words(words, row.start, row.stop, true, b)
        i += 1
      }
      for s in sky {
        fits_words(words, s.lo, s.hi, false, b)
      }
    }
  } else {
    for s in self.single() {
      fits_words(words, s.lo, s.hi, false, b)
    }
  }
  let out : Array[Byte] = []
  fits_card(out, "SIMPLE", "T")
  fits_card(out, "BITPIX", "8")
  fits_card(out, "NAXIS", "0")
  fits_card(out, "EXTEND", "T")
  fits_end(out)
  fits_card(out, "XTENSION", "'BINTABLE'")
  fits_card(out, "BITPIX", "8")
  fits_card(out, "NAXIS", "2")
  fits_card(out, "NAXIS1", if narrow { "4" } else { "8" })
  fits_card(out, "NAXIS2", words.length().to_string())
  fits_card(out, "PCOUNT", "0")
  fits_card(out, "GCOUNT", "1")
  fits_card(out, "TFIELDS", "1")
  fits_card(out, "TFORM1", if narrow { "'1J      '" } else { "'1K      '" })
  fits_card(
    out,
    "TTYPE1",
    if nuniq {
      "'UNIQ    '"
    } else if self.paired() {
      "'INTERLEAVED_SETS_OF_FLAGGED_RANGES'"
    } else {
      "'RANGE   '"
    },
  )
  fits_card(out, "MOCVERS", "'2.0     '")
  fits_card(
    out,
    "MOCDIM",
    if self.paired() {
      "'TIME.SPACE'"
    } else if self.so >= 0 {
      "'SPACE   '"
    } else {
      "'TIME    '"
    },
  )
  fits_card(out, "ORDERING", if nuniq { "'NUNIQ   '" } else { "'RANGE   '" })
  if self.so >= 0 {
    fits_card(out, "COORDSYS", "'C       '")
    fits_card(out, "MOCORD_S", self.so.to_string())
  }
  if self.time >= 0 {
    fits_card(out, "TIMESYS", "'TCB     '")
    fits_card(out, "MOCORD_T", self.time.to_string())
  }
  fits_end(out)
  for word in words {
    for i = (if narrow { 3 } else { 7 }); i >= 0; i = i - 1 {
      out.push((word >> (i * 8)).to_byte())
    }
  }
  while out.length() % 2880 != 0 {
    out.push(0)
  }
  Bytes::from_array(out)
}

///|
priv struct FitsStream {
  data : Bytes
  mut pos : Int32
}

///|
fn FitsStream::chars(r : FitsStream, n : Int32) -> String raise HealpixError {
  let out = StringBuilder()
  for i = 0; i < n; i = i + 1 {
    let c = r.data[r.pos].to_int()
    if c < 32 || c > 126 {
      raise InvalidData
    }
    out.write_char(c.to_char().unwrap())
    r.pos += 1
  }
  out.to_string()
}

///|
/// Only a null primary and a two-axis, one-field BINTABLE are supported.
/// Check exact indexed roots, not prefixes: e.g. NAXIS3A is not NAXISn.
/// FITS 4.0 section 4.1.2.1 forbids leading zeros on keyword indices.
fn fits_check_structure(
  key : String,
  primary : Bool,
) -> Unit raise HealpixError {
  // Neither HDU has a heap (PCOUNT = 0); the primary has no groups.
  if key == "THEAP" ||
    (primary && (key == "PCOUNT" || key == "GCOUNT" || key == "TFIELDS")) {
    raise InvalidData
  }
  let mut i = key.length()
  while i > 0 {
    let c = key.at(i - 1).to_int()
    if c < 48 || c > 57 {
      break
    }
    i -= 1
  }
  if i == key.length() {
    return
  }
  match key[:i] {
    "NAXIS" =>
      if primary || (key != "NAXIS1" && key != "NAXIS2") {
        raise InvalidData
      }
    "TFORM"
    | "TDIM"
    | "TSCAL"
    | "TZERO"
    | "TNULL"
    | "TTYPE"
    | "TUNIT"
    | "TDISP" => if primary || key[i:] != "1" { raise InvalidData }
    _ => ()
  }
}

///|
/// Keep only structural keys, so optional COMMENT/HISTORY cards can repeat.
fn FitsStream::header(
  r : FitsStream,
  first : String,
) -> Map[String, String] raise HealpixError {
  let fields : Map[String, String] = Map([])
  let primary = first == "SIMPLE"
  let required = if primary {
    ["SIMPLE", "BITPIX", "NAXIS"]
  } else {
    [
      "XTENSION", "BITPIX", "NAXIS", "NAXIS1", "NAXIS2", "PCOUNT", "GCOUNT", "TFIELDS",
    ]
  }
  let start = r.pos
  while true {
    if r.data.length() - r.pos < 80 {
      raise InvalidData
    }
    // FITS keywords are left-justified. A blank keyword is a commentary
    // card; blanks inside a nonempty keyword are not padding.
    let key = r.chars(8).trim_end().to_owned()
    for c in key {
      match c {
        'A'..<='Z' | '0'..<='9' | '-' | '_' => ()
        _ => raise InvalidData
      }
    }
    let card = (r.pos - start - 8) / 80
    if card < required.length() && key != required[card] {
      raise InvalidData
    }
    let assign = r.chars(2)
    let body = r.chars(70).trim().to_owned()
    if key == "END" {
      if assign != "  " || body != "" {
        raise InvalidData
      }
      while r.pos % 2880 != 0 {
        if r.data[r.pos] != 32 {
          raise InvalidData
        }
        r.pos += 1
      }
      break
    }
    fits_check_structure(key, primary)
    match key {
      "SIMPLE"
      | "BITPIX"
      | "NAXIS"
      | "XTENSION"
      | "NAXIS1"
      | "NAXIS2"
      | "TFIELDS"
      | "GCOUNT"
      | "PCOUNT"
      | "TFORM1"
      | "TDIM1"
      | "MOCVERS"
      | "MOCDIM"
      | "ORDERING"
      | "MOCORD_S"
      | "MOCORD_T"
      | "TIMESYS"
      | "COORDSYS"
      | "TSCAL1"
      | "TZERO1"
      | "TNULL1" => {
        if assign != "= " || fields.contains(key) {
          raise InvalidData
        }
        let quoted = body.has_prefix("'")
        let string_field = match key {
          "XTENSION"
          | "TFORM1"
          | "TDIM1"
          | "MOCVERS"
          | "MOCDIM"
          | "ORDERING"
          | "TIMESYS"
          | "COORDSYS" => true
          _ => false
        }
        if quoted != string_field {
          raise InvalidData
        }
        let mut end = if quoted { 1 } else { 0 }
        while end < body.length() &&
              body.at(end).to_int() != (if quoted { 39 } else { 47 }) {
          end += 1
        }
        if quoted &&
          (
            end == body.length() ||
            !(body[end + 1:].trim().is_empty() ||
            body[end + 1:].trim().has_prefix("/"))
          ) {
          raise InvalidData
        }
        let from = if quoted { 1 } else { 0 }
        // Only trailing spaces are insignificant inside a quoted value.
        fields[key] = body[from:end].trim_end().to_owned()
      }
      _ => ()
    }
  }
  fields
}

///|
fn fits_field(
  h : Map[String, String],
  key : String,
) -> String raise HealpixError {
  match h.get(key) {
    Some(v) => v
    None => raise InvalidData
  }
}

///|
fn fits_num(
  h : Map[String, String],
  key : String,
  signed~ : Bool = false,
) -> Int32 raise HealpixError {
  let r : MocReader = { text: fits_field(h, key), pos: 0, }
  let negative = r.peek() == 45
  if negative || r.peek() == 43 {
    r.pos += 1
  }
  let n = r.number(false)
  if r.peek() != -1 || (negative && !signed && n != 0) {
    raise InvalidData
  }
  if negative {
    -n
  } else {
    n
  }
}

///|
/// FITS 4.0 section 7.3: an omitted repeat count means one element.
fn fits_scalar_width(form : String) -> Int32 raise HealpixError {
  let r : MocReader = { text: form, pos: 0, }
  if r.peek() >= 48 && r.peek() <= 57 && r.number(false) != 1 {
    raise InvalidData
  }
  if r.pos + 1 != form.length() {
    raise InvalidData
  }
  match r.peek() {
    75 => 8 // K
    74 => 4 // J
    _ => raise InvalidData
  }
}

///|
/// FITS 4.0 section 7.3.2: unused array elements are undefined fill.
/// With a scalar TFORM1 every dimension must be one; no product is needed.
fn fits_scalar_shape(shape : String) -> Unit raise HealpixError {
  let r : MocReader = { text: shape, pos: 0, }
  r.expect(40) // (
  while true {
    r.space(false) |> ignore
    if r.number(false) != 1 {
      raise InvalidData
    }
    r.space(false) |> ignore
    if r.peek() != 44 { // ,
      break
    }
    r.pos += 1
  }
  r.expect(41) // )
  if r.peek() != -1 {
    raise InvalidData
  }
}

///|
/// Test FITS decimal metadata exactly, without rounding a non-identity
/// transform into one (or underflowing a nonzero offset to zero).
fn fits_identity_value(text : String, one~ : Bool) -> Bool {
  let r : MocReader = { text, pos: 0, }
  if r.peek() == 45 && one {
    return false
  }
  if r.peek() == 43 || r.peek() == 45 {
    r.pos += 1
  }
  let mut digits = 0
  let mut point = -1
  let mut unit = -1
  while true {
    let c = r.peek()
    if c == 46 && point < 0 {
      point = digits
    } else if c >= 48 && c <= 57 {
      if c != 48 {
        if !one || c != 49 || unit >= 0 {
          return false
        }
        unit = digits
      }
      digits += 1
    } else {
      break
    }
    r.pos += 1
  }
  if digits == 0 || (one && unit < 0) {
    return false
  }
  let mut exponent = 0
  if r.peek() == 69 || r.peek() == 68 { // E or D
    r.pos += 1
    let negative = r.peek() == 45
    if negative || r.peek() == 43 {
      r.pos += 1
    }
    let start = r.pos
    while r.peek() >= 48 && r.peek() <= 57 {
      // A card has at most 70 value characters. A larger shift can
      // never produce one, but a zero mantissa is still exactly zero.
      exponent = (exponent * 10 + r.peek() - 48).min(80)
      r.pos += 1
    }
    if start == r.pos {
      return false
    }
    if negative {
      exponent = -exponent
    }
  }
  let decimal = if point < 0 { digits } else { point }
  r.peek() == -1 && (!one || decimal + exponent == unit + 1)
}

///|
fn FitsStream::word(r : FitsStream, width : Int32) -> Int64 {
  let mut n = 0L
  for i = 0; i < width; i = i + 1 {
    n = (n << 8) | r.data[r.pos].to_int().to_int64()
    r.pos += 1
  }
  n
}

///|
fn FitsStream::uniq(
  r : FitsStream,
  order : Int32,
  n : Int32,
  width : Int32,
  b : MocBudget,
) -> Moc2 raise HealpixError {
  let spans = []
  let mut last = 3L
  for i = 0; i < n; i = i + 1 {
    b.cell()
    let v = r.word(width)
    if v <= last || v >= 4611686018427387904L || (width == 4 && v > 2147483647L) {
      raise InvalidData
    }
    last = v
    let mut k = 0
    while v >= 16L << (2 * k) {
      k += 1
    }
    if k > order {
      raise InvalidData
    }
    let index = v - (4L << (2 * k))
    axis_add(spans, false, k, index, index, b)
  }
  axis_only(false, order, axis_normalize(spans))
}

///|
fn FitsStream::ranges(
  r : FitsStream,
  so : Int32,
  to : Int32,
  n : Int32,
  b : MocBudget,
) -> Moc2 raise HealpixError {
  if n % 2 != 0 {
    raise InvalidData
  }
  let both = so >= 0 && to >= 0
  let rows = []
  let mut times : Array[Span64] = []
  let mut sky : Array[Span64] = []
  for i = 0; i < n / 2; i = i + 1 {
    b.take(1)
    let x = r.word(8)
    let y = r.word(8)
    if (x < 0L) != (y < 0L) || (!both && x < 0L) {
      raise InvalidData
    }
    let time = so < 0 || x < 0L
    let lo = x & 9223372036854775807L
    let hi = y & 9223372036854775807L
    let unit = axis_unit(time, if time { to } else { so })
    if hi <= lo || hi > axis_end(time) || lo % unit != 0L || hi % unit != 0L {
      raise InvalidRange
    }
    if both && time && !sky.is_empty() {
      slice_group(rows, times, sky, b)
      sky = []
      times = []
    }
    if both && !time && times.is_empty() {
      raise InvalidData
    }
    let out = if time { times } else { sky }
    if !out.is_empty() && lo < out[out.length() - 1].hi {
      raise InvalidData
    }
    span_push(out, lo, hi)
  }
  if !both {
    return axis_only(so < 0, so.max(to), if so < 0 { times } else { sky })
  }
  slice_group(rows, times, sky, b)
  { so, time: to, rows, }
}

///|
/// A dedicated MOC file, not an arbitrary multi-extension FITS container.
pub fn Moc2::from_fits(
  data : Bytes,
  limits : MocLimits,
) -> Moc2 raise HealpixError {
  if data.length() > 4194304 {
    raise ResourceLimit
  }
  if data.length() % 2880 != 0 {
    raise InvalidData
  }
  let r : FitsStream = { data, pos: 0, }
  let p = r.header("SIMPLE")
  if fits_field(p, "SIMPLE") != "T" ||
    fits_num(p, "NAXIS") != 0 ||
    ![8, 16, 32, 64, -32, -64].contains(fits_num(p, "BITPIX", signed=true)) {
    raise InvalidData
  }
  let h = r.header("XTENSION")
  if fits_field(h, "XTENSION") != "BINTABLE" ||
    fits_num(h, "BITPIX") != 8 ||
    fits_num(h, "NAXIS") != 2 ||
    fits_num(h, "TFIELDS") != 1 ||
    fits_num(h, "PCOUNT") != 0 ||
    fits_num(h, "GCOUNT") != 1 ||
    fits_field(h, "MOCVERS") != "2.0" ||
    h.contains("TNULL1") ||
    !fits_identity_value(h.get_or_default("TZERO1", "0"), one=false) ||
    !fits_identity_value(h.get_or_default("TSCAL1", "1"), one=true) {
    raise InvalidData
  }
  let dim = fits_field(h, "MOCDIM")
  if dim != "SPACE" && dim != "TIME" && dim != "TIME.SPACE" {
    raise InvalidData
  }
  let so = if dim == "TIME" {
    -1
  } else {
    let o = fits_num(h, "MOCORD_S")
    axis_unit(false, o) |> ignore
    if fits_field(h, "COORDSYS") != "C" {
      raise InvalidData
    }
    o
  }
  let to = if dim == "SPACE" {
    -1
  } else {
    let o = fits_num(h, "MOCORD_T")
    axis_unit(true, o) |> ignore
    if fits_field(h, "TIMESYS") != "TCB" {
      raise InvalidData
    }
    o
  }
  let width = fits_scalar_width(fits_field(h, "TFORM1"))
  if h.get("TDIM1") is Some(shape) {
    fits_scalar_shape(shape)
  }
  let n = fits_num(h, "NAXIS2")
  if fits_num(h, "NAXIS1") != width ||
    n > (data.length() - r.pos) / width ||
    (n * width + 2879) / 2880 * 2880 != data.length() - r.pos {
    raise InvalidData
  }
  let b = moc_budget(limits)
  let result = match fits_field(h, "ORDERING") {
    "NUNIQ" if to < 0 => r.uniq(so, n, width, b)
    "RANGE" if width == 8 => r.ranges(so, to, n, b)
    _ => raise InvalidData
  }
  while r.pos < data.length() {
    if data[r.pos] != 0 {
      raise InvalidData
    }
    r.pos += 1
  }
  result
}
