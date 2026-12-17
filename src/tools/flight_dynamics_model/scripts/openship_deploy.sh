#!/usr/bin/env bash
# Ask Openship to deploy the Flight Deck image that was just published, then report
# whether sim.arrowair.com is confirmed to run this commit (docs/hosting.md).
#
# Openship queues a deploy and answers 2xx at once; every accepted call pulls the
# "main" image and restarts the container, ending running flights. While a deploy
# runs it answers 502 DEPLOYMENT_IN_PROGRESS and changes nothing; a wrong URL or
# token answers 404. So the hook is called once: only a request that never reached
# the server (DNS or connection failure) is sent again. Afterwards /healthz is read
# (GET only, bounded) until it reports this commit with "ok": true, or a newer
# commit on main with "ok": true. It may be password-protected. If the server
# already runs this commit (or a newer one from main), the hook is not called.
#
# Outcome after an accepted call: confirmed (or replaced by a newer commit) passes;
# behind the password it warns; still an older commit or not ok after all checks
# fails. After DEPLOYMENT_IN_PROGRESS it only warns; after a lost answer it fails
# unless the commit is confirmed.
#
# Environment:
#   DEPLOY_HOOK_URL, DEPLOY_HOOK_TOKEN  repository secrets (never printed)
#   EXPECTED_COMMIT                     commit the server should report (default: GITHUB_SHA)
#   HEALTH_URL                          default https://sim.arrowair.com/healthz
#   HEALTH_CHECKS, HEALTH_PAUSE_S       default 20 checks, 30 s apart (each waits up to 10 s)
#   REMOTE                              git remote for main, to recognise newer commits (origin)
set -euo pipefail

url="${DEPLOY_HOOK_URL:-}"
token="${DEPLOY_HOOK_TOKEN:-}"
expected="${EXPECTED_COMMIT:-${GITHUB_SHA:-}}"
health="${HEALTH_URL:-https://sim.arrowair.com/healthz}"
checks="${HEALTH_CHECKS:-20}"
pause="${HEALTH_PAUSE_S:-30}"

if [ -z "$url" ]; then
  echo "OPENSHIP_DEPLOY_HOOK_URL is not set; skipping the deploy call"
  exit 0
fi
if [ -z "$token" ]; then
  echo "::error::OPENSHIP_DEPLOY_HOOK_URL is set but OPENSHIP_DEPLOY_HOOK_TOKEN is empty"
  exit 1
fi

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

# --- Reading /healthz (GET only) --------------------------------------------
# read_health sets reply (ok | protected | other), healthy (true only for a JSON
# boolean true in "ok"), running (the reported commit if it is a full SHA, else
# empty) and seen (a description for messages).
read_health() {
  local code=0 answer fields
  healthy=false running="" reply=other
  answer=$(curl --silent --max-time 10 --output "$work/health" --write-out '%{http_code}' "$health") || code=$?
  if [ "$code" -ne 0 ]; then
    seen="gave no answer (curl exit $code)"
  elif [ "$answer" = 401 ] || [ "$answer" = 403 ]; then
    reply=protected
    seen="has /healthz behind the password (HTTP $answer)"
  elif [ "$answer" != 200 ]; then
    seen="answered HTTP $answer"
  else
    fields=$(jq -r 'if type == "object" then "\(.ok == true) \(if (.model | type) == "string" then .model else "" end)" else "false " end' \
      "$work/health" 2>/dev/null) || fields="false "
    healthy=${fields%% *}
    running=${fields#* }
    if ! [[ "$running" =~ ^[0-9a-f]{40}$ ]]; then
      running=""
    fi
    reply=ok
    seen="reports ${running:-no valid commit} (ok: $healthy)"
  fi
}

# newer_on_main: is $1 a commit on main (as fetched now) that came after the expected one?
newer_on_main() {
  local candidate=$1 tip
  [ -n "$candidate" ] && [ "$candidate" != "$expected" ] || return 1
  git fetch --quiet --no-tags --filter=blob:none "${REMOTE:-origin}" main 2>/dev/null || return 1
  tip=$(git rev-parse --verify --quiet FETCH_HEAD) || return 1
  git merge-base --is-ancestor "$expected" "$candidate" 2>/dev/null &&
    git merge-base --is-ancestor "$candidate" "$tip" 2>/dev/null
}

# --- Already running? -------------------------------------------------------
# Every accepted call restarts the server, so do not call when it already runs
# this commit (a re-run) or a newer one from main.
if [ -n "$expected" ]; then
  read_health
  if [ "$reply" = ok ] && [ "$healthy" = true ]; then
    if [ "$running" = "$expected" ]; then
      echo "sim.arrowair.com already runs $expected and reports ok; not redeploying"
      exit 0
    elif newer_on_main "$running"; then
      echo "::notice::sim.arrowair.com already runs $running, a newer commit on main; not redeploying"
      exit 0
    fi
  fi
fi

# --- The deploy call --------------------------------------------------------
# The token goes to curl on stdin, not on its command line.
state=""
for attempt in 1 2 3; do
  code=0
  status=$(printf 'header = "Authorization: Bearer %s"\n' "$token" |
    curl --config - --silent --max-time 60 --request POST \
      --output "$work/answer" --write-out '%{http_code}' "$url") || code=$?
  case "$code" in
    0) break ;;
    6|7)  # Name or connection failure: the request never reached Openship.
      echo "Could not reach the deploy hook (curl exit $code, attempt $attempt of 3)"
      if [ "$attempt" -eq 3 ]; then
        echo "::error::The deploy hook could not be reached; nothing was deployed"
        exit 1
      fi
      sleep "${CONNECT_RETRY_PAUSE_S:-5}" ;;
    *)  # Timeout or lost answer: the deploy may have been accepted. Never call again.
      state=uncertain
      echo "::warning::No answer from the deploy hook (curl exit $code); it may or may not have accepted the deploy, so it is not called again"
      break ;;
  esac
done

if [ -z "$state" ]; then
  case "$status" in
    2??)
      state=accepted
      echo "Openship accepted the deploy (HTTP $status)" ;;
    404)
      echo "::error::The deploy hook answered 404: check OPENSHIP_DEPLOY_HOOK_URL and OPENSHIP_DEPLOY_HOOK_TOKEN"
      exit 1 ;;
    502)
      if grep -q DEPLOYMENT_IN_PROGRESS "$work/answer" 2>/dev/null; then
        state=busy
        echo "::warning::An earlier deploy is still running, so Openship ignored this call; it is not repeated"
      else
        echo "::error::The deploy hook answered HTTP 502"
        exit 1
      fi ;;
    *)
      echo "::error::The deploy hook answered HTTP $status"
      exit 1 ;;
  esac
fi

# --- Which commit does the server run? (GET only) ---------------------------
protected=false
last="was not checked"
if [ -n "$expected" ]; then
  for check in $(seq 1 "$checks"); do
    sleep "$pause"
    read_health
    last=$seen
    if [ "$reply" = protected ]; then
      protected=true
      break
    elif [ "$reply" = ok ] && [ "$healthy" = true ]; then
      if [ "$running" = "$expected" ]; then
        echo "sim.arrowair.com runs $expected and reports ok (check $check)"
        exit 0
      elif newer_on_main "$running"; then
        echo "::notice::sim.arrowair.com runs $running, a newer commit on main, and reports ok; its own run checks it"
        exit 0
      fi
    fi
    echo "Check $check of $checks: the server $last"
  done
fi

follow_up="Check https://sim.arrowair.com/healthz. To deploy again, re-run the run of the newest commit on main that changed the image (older runs publish nothing) or redeploy from Openship."
if [ "$protected" = true ]; then
  case "$state" in
    accepted)
      echo "::warning::Openship accepted the deploy; it cannot be confirmed because the server $last. $follow_up"
      exit 0 ;;
    busy)
      echo "::warning::An earlier deploy was running, so this call deployed nothing, and the server $last. $follow_up"
      exit 0 ;;
  esac
fi
case "$state" in
  accepted)
    echo "::error::Openship accepted the deploy, but after $checks checks the server $last. $follow_up"
    exit 1 ;;
  busy)
    echo "::warning::An earlier deploy was running, so this call deployed nothing; the server $last. $follow_up"
    exit 0 ;;
  uncertain)
    echo "::error::It is unknown whether the deploy was accepted, and the server $last. $follow_up"
    exit 1 ;;
esac
