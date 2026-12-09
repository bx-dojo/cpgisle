//! The files a run can read, by the names used on the command line.

use std::collections::HashMap;
use std::io::{self, Cursor};
use std::path::PathBuf;
use std::sync::Arc;

use cpgisle_io::input::{ByteSource, PathSource, ReadSeek};

/// Files supplied to a run (on the page: the files the user added).
pub trait FileSet {
    /// The file a command-line path refers to, if there is one.
    fn get(&self, name: &str) -> Option<Box<dyn ByteSource>>;
}

/// Bytes held in memory.
#[derive(Debug, Clone)]
pub struct MemSource {
    name: String,
    data: Arc<[u8]>,
}

impl MemSource {
    /// `data`, named `name` in messages.
    pub fn new(name: &str, data: impl Into<Arc<[u8]>>) -> Self {
        Self {
            name: name.to_owned(),
            data: data.into(),
        }
    }
}

impl ByteSource for MemSource {
    fn name(&self) -> &str {
        &self.name
    }

    fn size(&self) -> io::Result<u64> {
        Ok(self.data.len() as u64)
    }

    fn open(&self) -> io::Result<Box<dyn ReadSeek>> {
        Ok(Box::new(Cursor::new(Arc::clone(&self.data))))
    }
}

/// Files held in memory, by name.
#[derive(Debug, Clone, Default)]
pub struct MemFiles(pub HashMap<String, Arc<[u8]>>);

impl MemFiles {
    /// Add (or replace) a file.
    pub fn insert(&mut self, name: &str, data: impl Into<Arc<[u8]>>) {
        self.0.insert(name.to_owned(), data.into());
    }
}

impl FileSet for MemFiles {
    fn get(&self, name: &str) -> Option<Box<dyn ByteSource>> {
        self.0
            .get(name)
            .map(|d| Box::new(MemSource::new(name, Arc::clone(d))) as Box<dyn ByteSource>)
    }
}

/// The files of a directory on disk (native tests): names are paths
/// relative to it.
#[derive(Debug, Clone)]
pub struct DirFiles(pub PathBuf);

impl FileSet for DirFiles {
    fn get(&self, name: &str) -> Option<Box<dyn ByteSource>> {
        let path = self.0.join(name);
        // Messages name the file as on the command line, as the CLI does.
        path.is_file().then(|| {
            Box::new(NamedPath {
                inner: PathSource::new(&path),
                name: name.to_owned(),
            }) as Box<dyn ByteSource>
        })
    }
}

/// A file on disk named as on the command line.
#[derive(Debug)]
struct NamedPath {
    inner: PathSource,
    name: String,
}

impl ByteSource for NamedPath {
    fn name(&self) -> &str {
        &self.name
    }

    fn size(&self) -> io::Result<u64> {
        self.inner.size()
    }

    fn open(&self) -> io::Result<Box<dyn ReadSeek>> {
        self.inner.open()
    }
}
