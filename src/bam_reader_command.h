#pragma once
#include <cerrno>
#include <string>
#include <sys/wait.h>
#include <unistd.h>

namespace chromap {
namespace peaks {
// The input path is passed as a positional argument, never parsed as shell
// text. Close the read end before waiting, including on a reader error.
class BamCommand {
 public:
  int Start(const std::string& command, const std::string& path) {
    const std::string script = command + " \"$1\"";
    int fds[2];
    if (pipe(fds) < 0) return -1;
    child_ = fork();
    if (!child_) {
      close(fds[0]);
      if (dup2(fds[1], STDOUT_FILENO) < 0) _exit(126);
      close(fds[1]);
      execl("/bin/sh", "sh", "-c", script.c_str(), "bam-reader", path.c_str(), (char*)nullptr);
      _exit(127);
    }
    close(fds[1]);
    if (child_ < 0) {
      close(fds[0]);
      return -1;
    }
    return fds[0];
  }
  bool Wait(std::string* error) {
    if (child_ < 0) return true;
    int status = 0;
    pid_t r;
    do {
      r = waitpid(child_, &status, 0);
    } while (r < 0 && errno == EINTR);
    child_ = -1;
    if (r < 0 || !WIFEXITED(status) || WEXITSTATUS(status)) {
      if (error)
        *error =
            "BAM reader command failed" +
            (r > 0 && WIFEXITED(status) ? " with exit status " + std::to_string(WEXITSTATUS(status))
                                        : "");
      return false;
    }
    return true;
  }
  ~BamCommand() { Wait(nullptr); }

 private:
  pid_t child_ = -1;
};
}  // namespace peaks
}  // namespace chromap
