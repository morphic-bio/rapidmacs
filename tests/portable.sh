# Sourced by the test scripts: the GNU tools they use, on systems without them (macOS).
if [ "$(uname -s)" = Darwin ]; then
  zcat() { gzip -dc "$@"; }
  command -v md5sum >/dev/null 2>&1 || md5sum() { md5 -r "$@"; }
  # No limit is applied where `timeout` is missing.
  command -v timeout >/dev/null 2>&1 || timeout() { shift; "$@"; }
fi
# timed LOG COMMAND...: run the command and write GNU time's report to LOG, or
# BSD time's on macOS, where only the resident set size is named differently.
timed() {
  local log="$1"; shift
  if /usr/bin/time --version 2>&1 | grep -q GNU; then
    /usr/bin/time -v -o "$log" "$@"
  else
    /usr/bin/time -l -o "$log" "$@"
  fi
}
# The last argument is the file; a stand-in for GNU shuf with a fixed order.
command -v shuf >/dev/null 2>&1 || shuf() {
  perl -MList::Util=shuffle -e 'srand(1); print shuffle(<>);' "${@: -1}"
}
