//! The `ultra` command (`main.cpp`).

use std::fs::File;
use std::io::{self, BufWriter, Write};

use ultra_repeats::error::UltraError;
use ultra_repeats::cli::{
    large_tune_settings, medium_tune_settings, small_tune_settings, tune_settings_for_path,
    Settings, USAGE_ERROR_CODE,
};
use ultra_repeats::mask::output_masked_fasta;
use ultra_repeats::ultra::Ultra;
use ultra_repeats::writers::{fmt_f, fmt_g, note_closed_stdout, on_write_error, StdoutChecked};

/// `println!` that ends the program quietly on a closed pipe (and reports
/// other write errors) instead of panicking; see `writers::on_write_error`.
macro_rules! say {
    ($($arg:tt)*) => {
        ultra_repeats::writers::print_stdout(&format!("{}\n", format_args!($($arg)*)))
    };
}

/// Runs `ultra` over its input and writes the remaining repeats. A write
/// error ends the program as [`on_write_error`] says, before `ultra` is
/// dropped, so its buffered output is not written after the error.
fn run(ultra: &mut Ultra) {
    if let Err(e) = ultra.analyze_file().and_then(|()| ultra.output_repeats(true)) {
        // (an error reading the input)
        if let Some(u) = e.get_ref().and_then(|r| r.downcast_ref::<UltraError>()) {
            fail(u.clone(), 255);
        }
        on_write_error(&e);
    }
}

/// Ends the program with an error from the library (C++ `main` catching an
/// `UltraError`), as `code`.
fn fail(e: UltraError, code: i32) -> ! {
    let _ = io::stdout().flush();
    eprintln!("{e}");
    std::process::exit(code)
}

/// `Ultra::new`, or the error and exit status 255 (as for the files it
/// cannot open).
fn new_ultra(settings: &Settings) -> Ultra {
    Ultra::new(settings).unwrap_or_else(|e| fail(e, 255))
}

/// `Settings::assign_settings`, or the error and the status of a usage
/// error.
fn assign(settings: &mut Settings) {
    if let Err(e) = settings.assign_settings() {
        fail(e, USAGE_ERROR_CODE);
    }
}

/// C++ `main_wrapper`. Returns the process exit status.
fn main_wrapper(argv: &[String]) -> i32 {
    // Prepare settings
    let mut settings = Settings::new();
    settings.prepare_settings();
    if !settings.parse_input(argv) {
        exit(USAGE_ERROR_CODE);
    }

    assign(&mut settings);
    // Before anything is printed or written (the check does not open a pipe,
    // which could upset its writer)
    if !settings.show_memory && !settings.in_file.is_empty() && !input_readable(&settings.in_file) {
        let _ = io::stdout().flush();
        eprintln!("Unable to open file: {}", settings.in_file);
        exit(255);
    }
    // Opened before the analysis, so that a bad mask path fails at once
    let mut mask_out = None;
    if !settings.show_memory && settings.produce_mask {
        match File::create(&settings.mask_file) {
            Ok(f) => mask_out = Some(f),
            Err(_) => {
                let _ = io::stdout().flush();
                eprintln!("Unable to open mask file {}", settings.mask_file);
                exit(255);
            }
        }
    }
    if !settings.tune {
        settings.plan_threads();
    }
    let printed = if settings.show_memory {
        settings.print_memory_usage(&mut StdoutChecked)
    } else {
        let _ = io::stdout().flush();
        settings.print_memory_usage(&mut io::stderr().lock())
    };
    if let Err(e) = printed {
        on_write_error(&e);
    }
    if settings.show_memory {
        exit(0);
    }
    check_memory(&settings);

    // Tuning stuff.
    let mut coverage: Vec<u64> = Vec::new();
    let mut shuffled_coverage: Vec<u64> = Vec::new();
    let mut seq_length: u64 = 0;
    if settings.tune {
        // Get the parameters we are going to run with
        let param_strings: Vec<String>;
        if settings.tune_param_path.is_empty() {
            if settings.tune_medium {
                param_strings = medium_tune_settings();
            } else if settings.tune_large {
                param_strings = large_tune_settings();
            } else {
                param_strings = small_tune_settings();
            }
        } else {
            param_strings = tune_settings_for_path(&settings.tune_param_path);
        }

        // Run ULTRA on each parameter set
        say!("Performing parameter search...");
        say!("Coverage, False Discovery Rate, Parameters");

        let mut best_coverage_index: i32 = -1;
        let mut best_coverage: f64 = 0.0;
        for arg_string in &param_strings {
            let mut search_setting = Settings::new();
            search_setting.prepare_settings();
            search_setting.set_multi_option();
            if !search_setting.parse_multi_input(argv, arg_string) {
                exit(USAGE_ERROR_CODE);
            }
            assign(&mut search_setting);
            // The search runs write nothing, so they must not open (and so
            // empty) the -o file, as the C++ did.
            search_setting.out_file.clear();

            if !search_setting.tune_indels {
                search_setting.max_insert = 0;
                search_setting.max_delete = 0;
            }
            search_setting.suppress_out = true;
            search_setting.hide_settings = true;
            search_setting.produce_mask = true;
            search_setting.no_split = true;
            search_setting.max_split = 0;
            search_setting.ultra_out = false;
            search_setting.json_out = false;
            search_setting.bed_out = false;
            search_setting.bpaf_out = false;

            // We first get the normal coverage
            let mut ultra = new_ultra(&search_setting);
            run(&mut ultra);
            seq_length = reader_total_seq_length(&ultra);
            let cvg_tmp = ultra.coverage();
            let real_coverage = cvg_tmp as f64 / seq_length as f64;
            coverage.push(cvg_tmp);
            drop(ultra);

            // Next we get our shuffled coverage
            let mut ultra = new_ultra(&search_setting);
            ultra.shuffle_sequence = true;
            run(&mut ultra);
            let cvg_tmp = ultra.coverage();
            let false_coverage = cvg_tmp as f64 / seq_length as f64;
            shuffled_coverage.push(cvg_tmp);
            drop(ultra);

            let mut fdr = 1.0;
            if real_coverage > 0.0 {
                fdr = false_coverage / real_coverage;
            }

            if fdr <= settings.tune_fdr && real_coverage > best_coverage {
                best_coverage = real_coverage;
                best_coverage_index = coverage.len() as i32 - 1;
            }

            say!(
                "({}/{}): {}, {}, {}",
                coverage.len(),
                param_strings.len(),
                fmt_f(real_coverage, 5),
                fmt_f(fdr, 5),
                arg_string
            );
        }

        say!("----------------------------");
        if best_coverage_index >= 0 {
            let best = best_coverage_index as usize;
            let real_coverage = coverage[best] as f64 / seq_length as f64;
            let false_coverage = shuffled_coverage[best] as f64 / seq_length as f64;
            let fdr = false_coverage / real_coverage;

            say!(
                "Best coverage within FDR limit ({}): {}, {}, {}",
                fmt_f(settings.tune_fdr, 3),
                fmt_f(real_coverage, 5),
                fmt_f(fdr, 5),
                param_strings[best]
            );

            settings = Settings::new();
            settings.prepare_settings();
            settings.set_multi_option();
            if !settings.parse_multi_input(argv, &param_strings[best]) {
                exit(USAGE_ERROR_CODE);
            }
            assign(&mut settings);
        } else {
            say!(
                "No parameters found within FDR limit ({}).",
                fmt_f(settings.tune_fdr, 3)
            );
            exit(0);
        }

        if settings.tune_only {
            exit(0);
        }
    }

    // Perform the actual run
    let mut ultra = new_ultra(&settings);
    run(&mut ultra);
    let true_coverage: u64 = ultra.coverage();
    if let Some(f) = mask_out.take() {
        write_mask(&settings, f, &mut ultra);
    }
    if reader_total_seq_length(&ultra) == 0 {
        let _ = io::stdout().flush();
        eprintln!("Warning: no sequence found in {}", settings.in_file);
    }
    if !settings.disable_summary {
        seq_length = reader_total_seq_length(&ultra);
        // an empty input: 0, where the C++ prints -nan
        let coverage_ratio = if seq_length == 0 { 0.0 } else { true_coverage as f64 / seq_length as f64 };
        say!("----------------------------");
        say!(
            "Annotation Coverage: {} ({} / {})",
            fmt_f(coverage_ratio, 4),
            true_coverage,
            seq_length
        );
    }

    drop(ultra);
    if settings.estimate_fdr {
        settings.suppress_out = true;
        settings.hide_settings = true;
        settings.produce_mask = true;
        settings.no_split = true;
        settings.max_split = 0;
        settings.ultra_out = false;
        settings.json_out = false;
        settings.bed_out = false;
        settings.bpaf_out = false;
        settings.out_file = String::new();
        let mut ultra = new_ultra(&settings);
        ultra.shuffle_sequence = true;
        run(&mut ultra);
        let shuff_coverage = ultra.coverage();
        if true_coverage == 0 {
            say!("Estimated false discovery rate: undefined (no repeats found)");
        } else {
            let fdr: f32 = shuff_coverage as f32 / true_coverage as f32;
            say!("Estimated false discovery rate: {}", fmt_g(fdr as f64));
        }
        // The C++ never deletes this instance.
        drop(ultra);
    }

    0
}

fn reader_total_seq_length(ultra: &Ultra) -> u64 {
    ultra
        .reader
        .as_ref()
        .expect("reader")
        .fasta_reader
        .total_seq_length
}

/// Whether the input can be read: it exists, is not a directory, and (for a
/// regular file) opens. A pipe is not opened here: that would take from what
/// the reader is to read.
fn input_readable(path: &str) -> bool {
    match std::fs::metadata(path) {
        Ok(m) if m.is_dir() => false,
        Ok(m) if m.is_file() => File::open(path).is_ok(),
        Ok(_) => true,
        Err(_) => false,
    }
}

/// The masked FASTA output of `main`, to the mask file opened before the
/// analysis.
fn write_mask(settings: &Settings, f: File, ultra: &mut Ultra) {
    let mut w = BufWriter::new(f);
    let result = output_masked_fasta(
        &settings.in_file,
        &mut w,
        &mut ultra.masks_for_seq,
        settings.mask_with_n,
    )
    .and_then(|_| w.flush());
    if let Err(e) = result {
        let _ = io::stdout().flush();
        eprintln!("Unable to write mask file {}: {}", settings.mask_file, e);
        std::process::exit(255);
    }
}

/// Physical memory in bytes, where the system says (Linux `/proc/meminfo`,
/// macOS `sysctl hw.memsize`).
fn physical_memory() -> Option<u64> {
    if let Ok(text) = std::fs::read_to_string("/proc/meminfo") {
        let kb = text.lines().find_map(|l| l.strip_prefix("MemTotal:"))?.trim().strip_suffix("kB")?.trim().parse::<u64>().ok()?;
        return kb.checked_mul(1024);
    }
    // macOS: `sysctl -n hw.memsize` prints the bytes
    if cfg!(target_os = "macos") {
        let out = std::process::Command::new("/usr/sbin/sysctl").args(["-n", "hw.memsize"]).output().ok()?;
        return String::from_utf8(out.stdout).ok()?.trim().parse().ok();
    }
    None
}

/// Stop with a message when the settings need more memory than the machine
/// has (e.g. a very large `--period` or `--matrix_buffer`); the allocation
/// would abort the process.
fn check_memory(settings: &Settings) {
    let (need, _) = settings.memory_estimate();
    let have = physical_memory();
    // the estimate's low end is what most sequence needs; refuse only well
    // past it
    if !need.is_finite() || matches!(have, Some(h) if need / 2.0 > h as f64) {
        const GB: f64 = 1024.0 * 1024.0 * 1024.0;
        let _ = io::stdout().flush();
        match have {
            Some(h) if need.is_finite() => eprintln!(
                "These settings need about {:.1} GB of memory and this machine has {:.1} GB; lower --period, --matrix_buffer or --threads",
                need / GB,
                h as f64 / GB
            ),
            _ => eprintln!("These settings need more memory than can be addressed; lower --period or --matrix_buffer"),
        }
        std::process::exit(USAGE_ERROR_CODE);
    }
}

/// C `exit`: flushes stdout first.
fn exit(code: i32) -> ! {
    let _ = io::stdout().flush();
    std::process::exit(code)
}

/// Notes a closed stdout before Rust's runtime opens /dev/null on it (see
/// `note_closed_stdout`): the runtime does that from `main`, and these
/// constructors run before it.
extern "C" fn note_stdout_at_startup() {
    note_closed_stdout();
}

#[cfg(any(target_os = "linux", target_os = "android", target_os = "freebsd", target_os = "netbsd", target_os = "openbsd"))]
#[used]
#[link_section = ".init_array"]
static NOTE_STDOUT: extern "C" fn() = note_stdout_at_startup;

#[cfg(any(target_os = "macos", target_os = "ios"))]
#[used]
#[link_section = "__DATA,__mod_init_func"]
static NOTE_STDOUT: extern "C" fn() = note_stdout_at_startup;

fn main() {
    // Arguments that are not UTF-8 (possible in Linux file names) used to be
    // converted with replacement characters, so the input could not be
    // found, or output went to a file with another name.
    let mut argv: Vec<String> = Vec::new();
    for a in std::env::args_os() {
        match a.into_string() {
            Ok(s) => argv.push(s),
            Err(a) => {
                eprintln!("Argument '{}' is not valid UTF-8; ULTRA needs UTF-8 arguments and file names", a.to_string_lossy());
                std::process::exit(255);
            }
        }
    }
    let r = main_wrapper(&argv);
    let _ = io::stdout().flush();
    std::process::exit(r);
}
