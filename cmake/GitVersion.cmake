# GitVersion.cmake -- write git provenance into a generated source file.
#
# Run in script mode at BUILD time (from a custom target), so that the
# recorded state is always that of the tree actually being compiled,
# not that of the last `cmake` run:
#
#   cmake -DGIT_EXECUTABLE=... -DSRC_DIR=<repo dir> -DTEMPLATE=<file.in>
#         -DOUT=<generated file> -P GitVersion.cmake
#
# Variables available to the @VAR@ template:
#   GIT_BRANCH      current branch
#   GIT_COMMIT      full hash of HEAD; if tracked files have uncommitted
#                   changes: <hash>-dirty-<8 hex digits of MD5(git diff HEAD)>,
#                   so that every distinct uncommitted state is identifiable
#   GIT_HASH        same as GIT_COMMIT
#   GIT_DIRTY       0 or 1
#   GIT_DATE        date of the HEAD commit
#   GIT_COMMIT_MSG  subject line of the HEAD commit (C-string escaped)
#   COMPILE_TIME    time of the first build of this exact source state
#
# OUT is rewritten only when the git state changes, so an unchanged tree
# triggers no recompilation.  Untracked files and changes inside
# submodules are not counted as "dirty".

if(NOT GIT_EXECUTABLE)
  set(GIT_EXECUTABLE git)
endif()

macro(_git var)
  execute_process(COMMAND "${GIT_EXECUTABLE}" ${ARGN}
    WORKING_DIRECTORY "${SRC_DIR}"
    OUTPUT_VARIABLE ${var} RESULT_VARIABLE _rc
    ERROR_QUIET OUTPUT_STRIP_TRAILING_WHITESPACE)
  if(NOT _rc EQUAL 0)
    set(${var} "unknown")
  endif()
endmacro()

_git(GIT_BRANCH     rev-parse --abbrev-ref HEAD)
_git(GIT_COMMIT     rev-parse HEAD)
_git(GIT_DATE       log -1 --format=%ad --date=local)
_git(GIT_COMMIT_MSG log -1 --format=%s)
_git(_status        status --porcelain --untracked-files=no --ignore-submodules=dirty)

set(GIT_DIRTY 0)
if(_status AND NOT _status STREQUAL "unknown")
  set(GIT_DIRTY 1)
  _git(_diff diff HEAD --ignore-submodules=dirty)
  string(MD5 _md5 "${_diff}")
  string(SUBSTRING "${_md5}" 0 8 _md5)
  set(GIT_COMMIT "${GIT_COMMIT}-dirty-${_md5}")
endif()
set(GIT_HASH "${GIT_COMMIT}")

# Escape for use inside a C string literal
foreach(v GIT_BRANCH GIT_DATE GIT_COMMIT_MSG)
  string(REPLACE "\\" "\\\\" ${v} "${${v}}")
  string(REPLACE "\"" "\\\"" ${v} "${${v}}")
endforeach()

# Regenerate only if the state changed (the key excludes the time)
set(_key "${GIT_BRANCH}|${GIT_COMMIT}|${GIT_DATE}|${GIT_COMMIT_MSG}|${TEMPLATE}")
set(_keyfile "${OUT}.gitkey")
set(_old "")
if(EXISTS "${_keyfile}" AND EXISTS "${OUT}")
  file(READ "${_keyfile}" _old)
endif()

if(NOT _old STREQUAL _key)
  string(TIMESTAMP COMPILE_TIME "%Y-%m-%d %H:%M:%S %Z")
  configure_file("${TEMPLATE}" "${OUT}" @ONLY)
  file(WRITE "${_keyfile}" "${_key}")
  message(STATUS "Git provenance for ${SRC_DIR}: ${GIT_BRANCH}/${GIT_COMMIT}")
endif()
