//! Minimal S-expression reader for Specctra DSN files.
//!
//! Specctra files are lists of atoms and nested lists. Strings may be quoted with the
//! `string_quote` character (KiCad uses `"`); everything else is a bare token.

use anyhow::{anyhow, bail, Result};

#[derive(Debug, Clone, PartialEq)]
pub enum Sx {
    Atom(String),
    List(Vec<Sx>),
}

impl Sx {
    pub fn atom(&self) -> Option<&str> {
        match self {
            Sx::Atom(s) => Some(s),
            _ => None,
        }
    }

    pub fn list(&self) -> Option<&[Sx]> {
        match self {
            Sx::List(v) => Some(v),
            _ => None,
        }
    }

    /// Head keyword of a list, e.g. `padstack` for `(padstack ...)`.
    pub fn head(&self) -> Option<&str> {
        self.list().and_then(|v| v.first()).and_then(|s| s.atom())
    }

    pub fn is(&self, name: &str) -> bool {
        self.head().map(|h| h.eq_ignore_ascii_case(name)).unwrap_or(false)
    }

    /// Children of a list after the head keyword.
    pub fn args(&self) -> &[Sx] {
        match self.list() {
            Some(v) if !v.is_empty() => &v[1..],
            _ => &[],
        }
    }

    /// First child list with the given head.
    pub fn find(&self, name: &str) -> Option<&Sx> {
        self.args().iter().find(|c| c.is(name))
    }

    /// All child lists with the given head.
    pub fn find_all<'a>(&'a self, name: &'a str) -> impl Iterator<Item = &'a Sx> + 'a {
        self.args().iter().filter(move |c| c.is(name))
    }

    /// Atom argument at `i` (0 = first after the head).
    pub fn arg(&self, i: usize) -> Result<&str> {
        self.args()
            .get(i)
            .and_then(|a| a.atom())
            .ok_or_else(|| anyhow!("missing argument {} in ({} ...)", i, self.head().unwrap_or("?")))
    }

    pub fn arg_f64(&self, i: usize) -> Result<f64> {
        let s = self.arg(i)?;
        s.parse::<f64>()
            .map_err(|_| anyhow!("argument {} of ({} ...) is not a number: {:?}", i, self.head().unwrap_or("?"), s))
    }

    /// All bare atoms among the arguments (lists are skipped).
    pub fn atom_args(&self) -> Vec<&str> {
        self.args().iter().filter_map(|a| a.atom()).collect()
    }

    /// Numbers among the arguments from the `from`th on, in order (for coordinate lists).
    pub fn numbers(&self, from: usize) -> Vec<f64> {
        self.args().iter().skip(from).filter_map(|a| a.atom()?.parse::<f64>().ok()).collect()
    }
}

pub fn parse(text: &str) -> Result<Sx> {
    let mut p = Parser { s: text.as_bytes(), i: 0, quote: b'"' };
    p.skip_ws();
    p.value()
}

struct Parser<'a> {
    s: &'a [u8],
    i: usize,
    quote: u8,
}

impl<'a> Parser<'a> {
    fn skip_ws(&mut self) {
        while self.i < self.s.len() && self.s[self.i].is_ascii_whitespace() {
            self.i += 1;
        }
    }

    fn value(&mut self) -> Result<Sx> {
        if self.i >= self.s.len() {
            bail!("unexpected end of file");
        }
        let c = self.s[self.i];
        if c == b'(' {
            self.i += 1;
            let mut items = Vec::new();
            loop {
                self.skip_ws();
                if self.i >= self.s.len() {
                    bail!("unterminated list");
                }
                if self.s[self.i] == b')' {
                    self.i += 1;
                    break;
                }
                let v = self.value()?;
                // `(string_quote ")` tells us the quote character for the rest of the file
                if items.is_empty() {
                    if let Sx::Atom(ref h) = v {
                        if h == "string_quote" {
                            // the next character (after whitespace) is the quote char itself
                            self.skip_ws();
                            if self.i < self.s.len() && self.s[self.i] != b')' {
                                self.quote = self.s[self.i];
                                self.i += 1;
                            }
                        }
                    }
                }
                items.push(v);
            }
            Ok(Sx::List(items))
        } else if c == self.quote {
            self.i += 1;
            let start = self.i;
            while self.i < self.s.len() && self.s[self.i] != self.quote {
                self.i += 1;
            }
            if self.i >= self.s.len() {
                bail!("unterminated string");
            }
            let t = String::from_utf8_lossy(&self.s[start..self.i]).into_owned();
            self.i += 1;
            Ok(Sx::Atom(t))
        } else if c == b')' {
            bail!("unexpected ')' at byte {}", self.i);
        } else {
            let start = self.i;
            while self.i < self.s.len() {
                let d = self.s[self.i];
                if d.is_ascii_whitespace() || d == b'(' || d == b')' {
                    break;
                }
                self.i += 1;
            }
            Ok(Sx::Atom(String::from_utf8_lossy(&self.s[start..self.i]).into_owned()))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_nested() {
        let v = parse("(pcb \"a b\" (parser (string_quote \") (host_cad \"KiCad's Pcbnew\")) (x 1 2.5))").unwrap();
        assert!(v.is("pcb"));
        assert_eq!(v.arg(0).unwrap(), "a b");
        let x = v.find("x").unwrap();
        assert_eq!(x.numbers(0), vec![1.0, 2.5]);
        let p = v.find("parser").unwrap();
        assert_eq!(p.find("host_cad").unwrap().arg(0).unwrap(), "KiCad's Pcbnew");
    }
}
