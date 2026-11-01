//! A cache the threads share; a copy of it starts with the same contents.

use std::sync::{Mutex, MutexGuard};

#[derive(Default)]
pub struct Cache<T>(Mutex<T>);

impl<T> Cache<T> {
    pub fn new(v: T) -> Cache<T> {
        Cache(Mutex::new(v))
    }

    pub fn lock(&self) -> MutexGuard<'_, T> {
        self.0.lock().unwrap_or_else(|e| e.into_inner())
    }

    pub fn get_mut(&mut self) -> &mut T {
        self.0.get_mut().unwrap_or_else(|e| e.into_inner())
    }
}

impl<T: Clone> Clone for Cache<T> {
    fn clone(&self) -> Cache<T> {
        Cache::new(self.lock().clone())
    }
}
