//! Using ULTRA as a library: find repeats in an in-memory string with
//! `Ultra::find_repeats_in_string`. Port of upstream
//! `examples/library_example.cpp`; run with
//! `cargo run --release --example library_example`.

use ultra_repeats::cli::{string_to_args, Settings};
use ultra_repeats::ultra::Ultra;

fn print_repeats(ultra: &mut Ultra, s: &str) {
    println!("Finding repeats in string ``{}''", s);
    // Strings of any length work. The repeats are not filtered (--score,
    // --min_length, --min_unit) or joined as the command line does.
    let repeats = ultra.find_repeats_in_string(s);

    println!("Start Length Period Consensus");
    for r in &repeats {
        println!(
            "{} {} {} {}",
            r.sequence_start,
            r.repeat_length,
            r.repeat_period,
            String::from_utf8_lossy(&r.get_consensus())
        );
    }
    // The caller owns the returned repeats; they are dropped here.
    println!("---------");
}

fn main() {
    println!("Starting test of library.");

    // These are the settings we will use with ULTRA
    let mut settings = Settings::new();
    settings.run_without_reader = true; // This must be set to true when using as lib

    // We can also pass in an argument string to settings. The first word stands in
    // for the program name.
    let argv = string_to_args("ultra -p 25 -i 3 -d 3");
    settings.prepare_settings(); // This should be called before running parse_input()
    if !settings.parse_input(&argv) {
        std::process::exit(1);
    }

    // Finally, we call assign_settings()
    if let Err(e) = settings.assign_settings() {
        eprintln!("{e}");
        std::process::exit(1);
    }

    // We create a reusable ULTRA object
    let mut ultra = Ultra::new(&settings).unwrap_or_else(|e| {
        eprintln!("{e}");
        std::process::exit(1);
    });

    print_repeats(&mut ultra, "aaaaaaaaaaaaaaaaaaaaaaaaaa");
    print_repeats(
        &mut ultra,
        "aggtaaggtaaggtaaggtaaggtaagcggtataacatacagatctgactactactactactactactactactac",
    );

    println!("All positions reported are 0 indexed.");
}
