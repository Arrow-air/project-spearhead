#!/usr/bin/env bash
# Decide whether this workflow run may move the "main" image tag (and deploy it).
#
# "main" always holds the image of the newest commit on main that changed what
# the image is built from (the workflow's trigger paths). Only a run for exactly
# that commit may publish it: an older run (a re-run, a run that finished late)
# never replaces a newer image, and a run for a commit that changed something
# else (a manual run on a documentation commit) never replaces it with an
# identical image under another commit. Commits to other files after it do not
# stop it from publishing. Only main's own (first-parent) history counts: when a
# branch is merged, the merge commit is the one that changes the image on main,
# not the branch commits it brings in.
#
# Prints "current=true" or "current=false" (also to $GITHUB_OUTPUT when set) and
# exits 0 either way; exits 1 only when the decision cannot be made.
#
# Environment:
#   COMMIT   commit this run built (default: GITHUB_SHA)
#   REMOTE   remote to read main from (default: origin)
set -euo pipefail

# Keep in sync with on.push.paths in .github/workflows/flight-deck-image.yml
# (test_image_is_current.py checks this).
IMAGE_SOURCES=(
  src/tools/flight_dynamics_model
  docs/information-note/phase-1/Aerodynamics
  .github/workflows/flight-deck-image.yml
)

commit="${COMMIT:-${GITHUB_SHA:-}}"
remote="${REMOTE:-origin}"
if [ -z "$commit" ]; then
  echo "::error::No commit given (COMMIT or GITHUB_SHA)"
  exit 1
fi

answer() {
  echo "current=$1"
  if [ -n "${GITHUB_OUTPUT:-}" ]; then
    echo "current=$1" >> "$GITHUB_OUTPUT"
  fi
  exit 0
}

# Read main as it is now, not as it was when the run started.
if ! git fetch --quiet --no-tags --filter=blob:none "$remote" main; then
  echo "::error::Could not fetch $remote/main to check for newer images"
  exit 1
fi
main=$(git rev-parse FETCH_HEAD)

if ! git merge-base --is-ancestor "$commit" "$main"; then
  echo "::notice::$commit is not on main; the main image is left unchanged"
  answer false
fi

newest=$(git log --first-parent -1 --format=%H "$main" -- "${IMAGE_SOURCES[@]}")
if [ "$newest" = "$commit" ]; then
  echo "$commit is the newest commit on main that changes the image; it may publish it"
  answer true
fi
if git merge-base --is-ancestor "$newest" "$commit"; then
  echo "::notice::$commit does not change the image; main keeps the image of $newest"
else
  echo "::notice::A newer commit on main ($newest) changes the image; its run publishes and deploys it"
fi
answer false
