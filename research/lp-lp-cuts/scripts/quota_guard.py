#!/usr/bin/env python3
"""Read only five-hour quota telemetry from a local Codex rollout.

Print a pause decision, never credentials or conversation content. The caller
checkpoints and uses an interruptible timed wait when action is ``wait``.
This script does not launch a second agent or change goal lifecycle state.
"""
import argparse
import datetime as dt
import json
import math
from pathlib import Path
import time


def timestamp(value):
    if not isinstance(value, str):
        return None
    try:
        return dt.datetime.fromisoformat(value.replace("Z", "+00:00")).timestamp()
    except (ValueError, OverflowError):
        return None


def utc(value):
    return dt.datetime.fromtimestamp(value, dt.timezone.utc).isoformat()


def snapshots(lines, bucket="codex"):
    result = []
    for line in lines:
        try:
            event = json.loads(line)
            payload = event.get("payload", {})
            limits = payload.get("rate_limits", {})
            primary = limits.get("primary")
            observed = timestamp(event.get("timestamp"))
            if (payload.get("type") != "token_count" or
                    limits.get("limit_id") != bucket or not isinstance(primary, dict) or
                    primary.get("window_minutes") != 300 or observed is None):
                continue
            used, reset = float(primary["used_percent"]), float(primary["resets_at"])
            if not math.isfinite(used) or not 0 <= used <= 100 or not math.isfinite(reset):
                continue
            result.append(dict(observed=observed, used_percent=used, reset=reset, bucket=bucket))
        except (ValueError, TypeError, KeyError, AttributeError):
            continue
    return result


def decision(records, now, threshold=90.0, grace=60.0, stale_seconds=600.0):
    records = [r for r in records if r["observed"] <= now + 5.0]
    if not records:
        return dict(action="unknown", reason="no readable five-hour primary telemetry")
    latest = max(enumerate(records), key=lambda item: (item[1]["observed"], item[0]))[1]
    used, reset = latest["used_percent"], latest["reset"]
    result = dict(bucket=latest["bucket"], observed_utc=utc(latest["observed"]),
                  now_utc=utc(now), used_percent=used, reset_utc=utc(reset),
                  threshold_percent=threshold, caution=used >= 80.0)
    if now >= reset + grace:
        result.update(action="refresh", wait_seconds=0,
                      reason="recorded window expired; obtain a fresh observation before substantial work")
    elif used >= threshold:
        result.update(action="wait", wait_seconds=max(0, math.ceil(reset + grace - now)),
                      resume_after_utc=utc(reset + grace),
                      reason="checkpoint, stop model work, and wait through recorded reset plus grace")
    elif now - latest["observed"] > stale_seconds:
        result.update(action="refresh", wait_seconds=0,
                      reason="low-usage observation is stale; do not infer current quota")
    else:
        result.update(action="work", wait_seconds=0,
                      reason="fresh telemetry below pause threshold")
    return result


def self_test():
    def event(used, reset=20000, observed="1970-01-01T02:46:40Z", bucket="codex"):
        return json.dumps(dict(timestamp=observed, payload=dict(type="token_count",
            rate_limits=dict(limit_id=bucket, primary=dict(used_percent=used,
                resets_at=reset, window_minutes=300)))))
    below = snapshots([event(89)])
    at = snapshots([event(90)])
    assert decision(below, 10000)["action"] == "work"
    assert decision(at, 10000)["action"] == "wait"
    assert decision(at, 10000)["wait_seconds"] == 10060
    assert decision(at, 20061)["action"] == "refresh"
    assert decision(below, 11000)["action"] == "refresh"
    assert decision([], 10000)["action"] == "unknown"
    assert snapshots([event(99, bucket="other"), "bad json"]) == []
    # Missing telemetry on a different model bucket must not erase a known
    # primary snapshot; expiry/freshness still prevents stale assumptions.
    null = json.dumps(dict(timestamp="1970-01-01T02:46:41Z", payload=dict(
        type="token_count", rate_limits=dict(limit_id="premium", primary=None))))
    assert len(snapshots([event(91), null])) == 1
    future = dict(at[0], observed=15000, used_percent=2)
    assert decision(at + [future], 10000)["action"] == "wait"
    print(json.dumps(dict(self_test="passed", checks=9)))


def recent_snapshots(path, bucket):
    # Ordinary checks read only a bounded tail, avoiding a full conversation
    # scan while numerical benchmarks run. Replay checks use the full file.
    with path.open("rb") as stream:
        stream.seek(0, 2)
        size = stream.tell()
        for budget in (65536, 262144, 1048576, 4194304, 8388608):
            start = max(0, size-budget)
            stream.seek(start)
            content = stream.read()
            if start:
                content = content.partition(b"\n")[2]
            records = snapshots(content.decode("utf-8", errors="replace").splitlines(), bucket)
            if records:
                return records
    return []


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rollout", type=Path)
    parser.add_argument("--bucket", default="codex")
    parser.add_argument("--threshold", type=float, default=90.0)
    parser.add_argument("--grace-seconds", type=float, default=60.0)
    parser.add_argument("--now", help="UTC ISO timestamp, for replay checks")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return
    if args.rollout is None:
        parser.error("--rollout is required")
    if (not math.isfinite(args.threshold) or not 0 < args.threshold <= 100 or
            not math.isfinite(args.grace_seconds) or args.grace_seconds < 0):
        parser.error("invalid threshold or grace")
    now = timestamp(args.now) if args.now else time.time()
    if now is None:
        parser.error("invalid --now timestamp")
    if args.now:
        with args.rollout.open() as stream:
            records = snapshots(stream, args.bucket)
    else:
        records = recent_snapshots(args.rollout, args.bucket)
    print(json.dumps(decision(records, now, args.threshold, args.grace_seconds), indent=2))


if __name__ == "__main__":
    main()
