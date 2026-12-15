//! Capture one input identity per sort, not one copy per buffered record.

use std::path::PathBuf;

use super::invariant;
use crate::{error::Result, record::InputSource};

pub(super) enum Provenance {
    Unseen,
    Absent,
    #[cfg(feature = "server")]
    UploadedSingle,

    #[cfg(feature = "server")]
    UploadedInterleavedPaired,

    Ena(String),
    LocalSingle(PathBuf),
    LocalInterleavedPaired(PathBuf),
    LocalPaired(PathBuf, PathBuf),
}

impl Provenance {
    fn capture(source: InputSource<'_>) -> Self {
        match source {
            #[cfg(feature = "server")]
            InputSource::UploadedSingle => Self::UploadedSingle,

            #[cfg(feature = "server")]
            InputSource::UploadedInterleavedPaired => Self::UploadedInterleavedPaired,

            InputSource::Ena { accession } => Self::Ena(accession.to_owned()),
            InputSource::LocalSingle { input } => Self::LocalSingle(input.to_owned()),
            InputSource::LocalInterleavedPaired { input } => {
                Self::LocalInterleavedPaired(input.to_owned())
            }
            InputSource::LocalPaired { input1, input2 } => {
                Self::LocalPaired(input1.to_owned(), input2.to_owned())
            }
        }
    }

    pub(super) fn view(&self) -> Option<InputSource<'_>> {
        Some(match self {
            Self::Unseen | Self::Absent => return None,
            #[cfg(feature = "server")]
            Self::UploadedSingle => InputSource::UploadedSingle,

            #[cfg(feature = "server")]
            Self::UploadedInterleavedPaired => InputSource::UploadedInterleavedPaired,

            Self::Ena(accession) => InputSource::Ena { accession },
            Self::LocalSingle(input) => InputSource::LocalSingle { input },
            Self::LocalInterleavedPaired(input) => InputSource::LocalInterleavedPaired { input },
            Self::LocalPaired(input1, input2) => InputSource::LocalPaired { input1, input2 },
        })
    }

    pub(super) fn check(&mut self, source: Option<InputSource<'_>>) -> Result<()> {
        if matches!(self, Self::Unseen) {
            *self = source.map_or(Self::Absent, Self::capture);
        } else if self.view() != source {
            return Err(invariant(
                "sort received records with differing input provenance",
            ));
        }
        Ok(())
    }
}
