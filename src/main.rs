mod cli;

use kira_intervals::{Error, Hardware};
use std::{
    io::{self, Write},
    process::ExitCode,
};

fn main() -> ExitCode {
    let result = (|| {
        let backend = Hardware::detect()?.backend();
        let mut output = io::BufWriter::new(io::stdout().lock());
        cli::run(std::env::args().skip(1), backend, &mut output)?;
        output.flush()?;
        Ok(())
    })();
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(Error::Io(error)) if error.kind() == io::ErrorKind::BrokenPipe => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("Error: {error}");
            ExitCode::FAILURE
        }
    }
}
