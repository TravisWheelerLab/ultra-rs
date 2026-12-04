//! Rust port of ULTRA (ULTRA Locates Tandemly Repetitive Areas).
//!
//! Upstream: <https://github.com/TravisWheelerLab/ULTRA> (ULTRA 1.4). Each
//! module corresponds to one C++ translation unit of the same name, except
//! [`ultrafast`], the FasTAN and ULTRA hybrid behind the `ultrafast` command.

pub mod bpaf;
pub mod cli;
pub mod column_team;
pub mod error;
pub mod fasta_reader;
pub mod file_reader;
pub mod mask;
pub mod repeat;
pub mod repeat_splitter;
pub mod sequence_stream;
pub mod sequence_window;
pub mod sparse_walk;
pub mod std_sort;
pub mod symbol;
pub mod ultra;
pub mod ultrafast;
pub mod umatrix;
pub mod stream_scheduler;
pub mod umodel;
pub mod wrap_align;
pub mod writers;
