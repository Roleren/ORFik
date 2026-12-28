// Writer lock of the fst count tables: a real OS lock (flock(2)) on a lock file.
//
// Why the kernel and not a pid file: a lock directory plus pid inspection cannot be made
// single-winner (two processes that both see one stale lock can both take it over, a delayed
// takeover displaces the fresh owner, a pid is meaningless across containers and is reused),
// and a live owner must never be displaced. flock(2) gives exactly one holder per file and the
// kernel releases it when the process dies, so there is no staleness to guess about.
//
// O_CLOEXEC: a child process (Rscript, callr, STAR ...) must not inherit the lock, or closing it
// there would release a lock this process still holds.
#include <Rcpp.h>
#ifndef _WIN32
#include <sys/file.h>
#include <fcntl.h>
#include <unistd.h>
#include <errno.h>
#include <string.h>
#endif

// Take an exclusive flock(2) on a lock file. Returns list(fd, errno, message): fd >= 0 is the open
// descriptor that holds the lock; fd < 0 with errno EWOULDBLOCK/EAGAIN means another process holds
// it, and ENOLCK/EOPNOTSUPP/ENOSYS/EINVAL/EBADF that this file system cannot lock.
// [[Rcpp::export]]
Rcpp::List ctfst_flock_acquire(std::string path) {
#ifdef _WIN32
  return Rcpp::List::create(Rcpp::Named("fd") = -1, Rcpp::Named("errno") = -1,
                            Rcpp::Named("message") = "flock(2) is not available on Windows");
#else
  int fd = open(path.c_str(), O_RDWR | O_CREAT | O_CLOEXEC, 0666);
  if (fd < 0) {
    int e = errno;
    return Rcpp::List::create(Rcpp::Named("fd") = -1, Rcpp::Named("errno") = e,
                              Rcpp::Named("message") = std::string(strerror(e)));
  }
  if (flock(fd, LOCK_EX | LOCK_NB) != 0) {
    int e = errno;
    close(fd);
    return Rcpp::List::create(Rcpp::Named("fd") = -1, Rcpp::Named("errno") = e,
                              Rcpp::Named("message") = std::string(strerror(e)));
  }
  return Rcpp::List::create(Rcpp::Named("fd") = fd, Rcpp::Named("errno") = 0,
                            Rcpp::Named("message") = "");
#endif
}

// Release an flock taken by ctfst_flock_acquire (closes the descriptor). 0 on success.
// [[Rcpp::export]]
int ctfst_flock_release(int fd) {
#ifdef _WIN32
  return -1;
#else
  if (fd < 0) return -1;
  flock(fd, LOCK_UN);
  return close(fd);
#endif
}
