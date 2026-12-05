//! An error that ends an analysis (C++ `UltraError.hpp`): settings that
//! cannot be used, a file that cannot be opened or written, or a matrix too
//! large for memory. The library returns it rather than ending the process,
//! so that a program using the library can handle it; the `ultra` command
//! prints it and exits. (Internal checks that only a bug could fail still
//! panic.)

use std::fmt;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UltraError {
    message: String,
}

impl UltraError {
    pub fn new(message: impl Into<String>) -> Self {
        UltraError { message: message.into() }
    }

    pub fn message(&self) -> &str {
        &self.message
    }
}

impl fmt::Display for UltraError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for UltraError {}
