// Whether two paths name the same file, before either is opened for writing.
#pragma once

#include <limits.h>
#include <fcntl.h>
#include <stdlib.h>
#include <strings.h>
#include <sys/stat.h>
#include <unistd.h>

#include <string>

namespace chromap {
namespace peaks {

// The path a write to `path` would reach: symbolic links are followed, also a
// link whose target does not exist yet. Empty if it cannot be resolved.
inline std::string WriteTarget(std::string path) {
  for (int hops = 0; hops < 40 && !path.empty(); ++hops) {
    char real[PATH_MAX];
    if (realpath(path.c_str(), real)) return real;
    const size_t slash = path.rfind('/');
    const std::string dir = slash == std::string::npos ? "." : slash == 0 ? "/" : path.substr(0, slash);
    const std::string base = slash == std::string::npos ? path : path.substr(slash + 1);
    char link[PATH_MAX];
    const ssize_t n = readlink(path.c_str(), link, sizeof(link));
    if (n < 0 || n == static_cast<ssize_t>(sizeof(link))) {
      if (!realpath(dir.c_str(), real)) return "";
      const std::string parent = real;
      return parent == "/" ? parent + base : parent + "/" + base;
    }
    const std::string target(link, n);
    path = !target.empty() && target[0] == '/' ? target : dir + "/" + target;
  }
  return "";
}

// Devices and pipes are never the same file here: /dev/null may be given twice.
inline bool SameFile(const std::string& a, const std::string& b) {
  if (a.empty() || b.empty()) return false;
  struct stat sa, sb;
  const bool ea = stat(a.c_str(), &sa) == 0, eb = stat(b.c_str(), &sb) == 0;
  if ((ea && !S_ISREG(sa.st_mode)) || (eb && !S_ISREG(sb.st_mode))) return false;
  if (ea && eb) return sa.st_dev == sb.st_dev && sa.st_ino == sb.st_ino;
  if (ea != eb) return false;
  const std::string ta = WriteTarget(a), tb = WriteTarget(b);
  if (ta.empty() || ta.size() != tb.size()) return false;
  if (ta == tb) return true;
#ifdef _PC_CASE_SENSITIVE
  // macOS: a disk may not distinguish x.bdg from X.bdg.
  const std::string dir = ta.substr(0, ta.rfind('/') + 1);
  if (pathconf(dir.c_str(), _PC_CASE_SENSITIVE) == 0) return strcasecmp(ta.c_str(), tb.c_str()) == 0;
#endif
  return false;
}

// `input` as a reader opens it: "-", /dev/stdin and /dev/fd/N are the file behind them.
inline bool InputStat(const std::string& input, struct stat* st) {
  if (input == "-" || input == "/dev/stdin") return fstat(STDIN_FILENO, st) == 0;
  if (input.compare(0, 8, "/dev/fd/") == 0) return fstat(atoi(input.c_str() + 8), st) == 0;
  return stat(input.c_str(), st) == 0;
}

inline bool OverwritesInput(const std::string& output, const std::string& input) {
  struct stat so, si;
  if (output.empty() || input.empty() || stat(output.c_str(), &so) != 0 || !InputStat(input, &si))
    return false;
  return S_ISREG(so.st_mode) && S_ISREG(si.st_mode) && so.st_dev == si.st_dev && so.st_ino == si.st_ino;
}

}  // namespace peaks
}  // namespace chromap
