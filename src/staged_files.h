// Output files that replace earlier ones only together, once all are complete.
#pragma once

#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

#include "path_identity.h"

namespace chromap {
namespace peaks {

// Each file is written as .rapidmacs-PID-N.tmp in its destination's directory.
// Commit() renames them over the destinations; if one rename fails, the
// destinations already replaced get their earlier files back.
class StagedFiles {
 public:
  StagedFiles() = default;
  StagedFiles(const StagedFiles&) = delete;
  StagedFiles& operator=(const StagedFiles&) = delete;
  ~StagedFiles() {
    for (auto& f : files_) {
      if (f.file) std::fclose(f.file);
      if (!f.temp.empty()) unlink(f.temp.c_str());
    }
  }

  // The stream, or null when `path` cannot be written as a regular file.
  FILE* Open(const std::string& path) {
    File f;
    f.path = path;
    f.target = WriteTarget(path);
    if (f.target.empty()) return nullptr;
    struct stat st;
    const bool exists = stat(f.target.c_str(), &st) == 0;
    if (exists && (!S_ISREG(st.st_mode) || access(f.target.c_str(), W_OK) != 0)) return nullptr;
    const int fd = Unique(f.target, ".tmp", &f.temp);
    if (fd < 0) return nullptr;
    if (exists) (void)fchmod(fd, st.st_mode & 07777);
    f.file = fdopen(fd, "w");
    if (!f.file) {
      close(fd);
      unlink(f.temp.c_str());
      return nullptr;
    }
    files_.push_back(f);
    return f.file;
  }

  // Finish every file; nothing is replaced yet.
  bool Close(int64_t* bytes, std::string* error) {
    for (auto& f : files_) {
      const off_t at = ftello(f.file);
      const bool written = !std::ferror(f.file);
      const bool closed = std::fclose(f.file) == 0;
      f.file = nullptr;
      if (!written || !closed || at < 0) {
        *error = "Cannot write " + f.path;
        return false;
      }
      *bytes += at;
    }
    return true;
  }

  bool Commit(std::string* error) {
    for (auto& f : files_)
      if (!Keep(&f)) return Undo("Cannot replace " + f.path, error);
    for (auto& f : files_) {
      if (std::rename(f.temp.c_str(), f.target.c_str()) != 0)
        return Undo("Cannot replace " + f.path, error);
      f.temp.clear();
      f.placed = true;
    }
    for (auto& f : files_)
      if (!f.kept.empty()) unlink(f.kept.c_str());
    return true;
  }

 private:
  struct File {
    std::string path, target, temp, kept;
    FILE* file = nullptr;
    bool placed = false;
  };

  // A new file beside `target`, under a short name: the target's own name may
  // be as long as the file system allows.
  static int Unique(const std::string& target, const char* suffix, std::string* name) {
    const std::string dir = target.substr(0, target.rfind('/') + 1);
    for (int i = 0; i < 1000; ++i) {
      *name = dir + ".rapidmacs-" + std::to_string(getpid()) + "-" + std::to_string(i) + suffix;
      const int fd = open(name->c_str(), O_WRONLY | O_CREAT | O_EXCL, 0666);
      if (fd >= 0) return fd;
      if (errno != EEXIST) break;
    }
    name->clear();
    return -1;
  }

  // Give the earlier file a second name, so that it can be put back.
  static bool Keep(File* f) {
    struct stat st;
    if (lstat(f->target.c_str(), &st) != 0) return errno == ENOENT;
    if (!S_ISREG(st.st_mode)) return false;
    std::string name;
    const int fd = Unique(f->target, ".old", &name);
    if (fd < 0) return false;
    close(fd);
    unlink(name.c_str());
    // Not every file system has hard links.
    if (link(f->target.c_str(), name.c_str()) != 0 &&
        std::rename(f->target.c_str(), name.c_str()) != 0)
      return false;
    f->kept = name;
    return true;
  }

  bool Undo(const std::string& what, std::string* error) {
    *error = what;
    for (auto& f : files_) {
      if (!f.kept.empty()) {
        // Two names of one file: rename() then leaves both.
        if (std::rename(f.kept.c_str(), f.target.c_str()) == 0) unlink(f.kept.c_str());
        else *error += "; the earlier file is " + f.kept;
      } else if (f.placed) {
        unlink(f.target.c_str());
      }
    }
    return false;
  }

  std::vector<File> files_;
};

}  // namespace peaks
}  // namespace chromap
