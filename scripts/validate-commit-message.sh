#!/bin/sh
set -eu

if [ "$#" -ne 1 ]; then
    printf >&2 'usage: %s <commit-message-file>\n' "$0"
    exit 2
fi

message_file=$1
if [ ! -r "$message_file" ]; then
    printf >&2 'commit message file is not readable: %s\n' "$message_file"
    exit 2
fi

# The message as git keeps it: up to the scissors line of `commit -v`, without comment lines.
message=$(sed -e '/^# -\{24\} >8 -\{24\}$/,$d' -e '/^#/d' "$message_file")
subject=$(printf '%s\n' "$message" | sed -n '1p')
body=$(printf '%s\n' "$message" | sed -n '2,$p' | grep -v '^[[:space:]]*$' || true)

if [ "${#subject}" -gt 72 ]; then
    printf >&2 '\nCommit subject is %s characters long; the limit is 72:\n  %s\n\n' "${#subject}" "$subject"
    exit 1
fi

if [ -n "$body" ]; then
    printf >&2 '\nA commit message is its subject line only; remove the body:\n%s\n\n' "$body"
    exit 1
fi

# A letter-number code such as A1 or B12 names a work item, not the change. Chemistry
# names (R9, R10), quality scores (Q20) and 16S regions (V4) are words of the field.
codes=$(printf '%s\n' "$subject" | LC_ALL=C grep -Eo '(^|[^[:alnum:]])[A-Z][0-9]{1,2}[a-z]?([^[:alnum:]]|$)' \
    | LC_ALL=C sed -e 's/^[^[:alnum:]]//' -e 's/[^[:alnum:]]$//' \
    | LC_ALL=C grep -Ev '^(R9|R10|Q[0-9]+|V[1-9])$' || true)
if [ -n "$codes" ]; then
    printf >&2 '\nCommit subject names a code (%s); say what the change does instead:\n  %s\n\n' \
        "$(printf '%s' "$codes" | tr '\n' ' ' | sed 's/ $//')" "$subject"
    exit 1
fi

pattern='^(build|chore|ci|docs|feat|fix|perf|refactor|revert|style|test)(\([a-z0-9][a-z0-9._/-]*\))?!?: [^[:space:]].*$'

if printf '%s\n' "$subject" | LC_ALL=C grep -Eq "$pattern"; then
    exit 0
fi

printf >&2 '\nInvalid commit subject:\n  %s\n\n' "$subject"
printf >&2 'Use Conventional Commit format:\n'
printf >&2 '  <type>[optional scope][optional !]: <description>\n\n'
printf >&2 'Allowed types: build, chore, ci, docs, feat, fix, perf, refactor, revert, style, test\n\n'
printf >&2 'Examples:\n'
printf >&2 '  feat(index): add taxonomy audit\n'
printf >&2 '  fix: reject empty FASTQ input\n'
printf >&2 '  perf!: change the index layout\n\n'
exit 1
