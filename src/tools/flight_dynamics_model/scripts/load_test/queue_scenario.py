"""Hosted Flight Deck load test (docs/hosting.md): two flights, queued spectators,
leaving, a closed page, a late visitor, Stop and promotion.

Usage: python queue_scenario.py URL FLIGHT_SECONDS

Run it against a server started with ``--public --max-flights 2``. Every visitor
is its own browser context (own cookie and session). Prints one JSON line per
measurement and a final "summary" line: "result" is "fail" if any functional check
failed (a flight did not start, a Start was not queued, leaving or Stop did not
work, a closed page stayed queued, promotions out of order or missing), and the
exit code is then 1. Performance targets are reported separately
("performance_targets", "all_targets_met") and do not change the result. Needs
Playwright with Chromium.
"""
import asyncio
import json
import re
import sys
import time
import urllib.request

from playwright.async_api import async_playwright

URL, DURATION = sys.argv[1], sys.argv[2]
T0 = time.monotonic()
ws_bytes = {}
page_ready = {}


def log(event, **data):
    print(json.dumps({"t": round(time.monotonic() - T0, 1), "event": event, **data}), flush=True)


async def visitor(browser, name):
    context = await browser.new_context(viewport={"width": 1400, "height": 1000})
    page = await context.new_page()
    ws_bytes[name] = 0
    def on_ws(ws):
        ws.on("framereceived", lambda payload: ws_bytes.__setitem__(name, ws_bytes[name] + len(payload)))
    page.on("websocket", on_ws)
    loads = [0]
    def on_load(_):
        loads[0] += 1
        if loads[0] > 1:
            log("page reloaded", visitor=name, loads=loads[0])
    page.on("load", on_load)
    page.on("websocket", lambda ws: ws.on("close", lambda _: log("websocket closed", visitor=name)))
    page.on("console", lambda m: log("console", visitor=name, text=m.text[:160]) if m.type in ("error", "warning") and "arrowair" not in m.text and "ERR_TUNNEL" not in m.text else None)
    start = time.monotonic()
    await page.goto(URL, timeout=300000)
    loaded = time.monotonic() - start
    await page.get_by_role("button", name="Start flight").wait_for(timeout=300000)
    await page.wait_for_function("() => window.socket && window.socket.connected", timeout=300000)
    interactive = time.monotonic() - start
    page_ready[name] = round(interactive, 2)
    log("page ready", visitor=name, html_s=round(loaded, 2), interactive_s=round(interactive, 2))
    return context, page


async def visible(page, text):
    banner = page.locator(f"text={text}")
    return bool(await banner.count()) and await banner.first.is_visible()


async def wait_until(check, limit_s=300, step_ms=100):
    start = time.monotonic()
    while time.monotonic() - start < limit_s:
        if await check():
            return time.monotonic() - start
        await asyncio.sleep(step_ms/1000)
    return None


async def queue_number(page):
    try:
        text = await asyncio.wait_for(page.evaluate(
            "() => (document.body.innerText.match(/number (\\d+) in the queue/) || [])[1] || null"), 10)
    except Exception:
        return None
    return int(text) if text else None


async def own_flight(page):
    """True once this visitor's own flight launches (queue banner gone, Stop flight shown)."""
    try:
        stop = await asyncio.wait_for(page.get_by_role("button", name="Stop flight").is_visible(), 10)
    except Exception:
        return False
    return (await queue_number(page)) is None and stop


async def press_start(page, name, duration=None, tab="Overview"):
    if duration:
        field = page.get_by_label("Flight duration (s)").or_(page.get_by_label("Hover time (s)"))
        await field.first.fill(duration)
        await field.first.press("Tab")
        await page.wait_for_timeout(300)
    await page.get_by_role("tab", name=tab).click()
    clicked = time.monotonic()
    await page.get_by_role("button", name="Start flight").click()
    return clicked


async def speed(page):
    try:
        text = await asyncio.wait_for(page.evaluate(
            "() => (document.body.innerText.match(/Simulation speed · ([0-9.]+)× real time/) || [])[1] || null"), 10)
        return float(text) if text else None
    except Exception as exc:
        return f"unavailable ({type(exc).__name__})"


async def server_queue():
    """Queued visitors as the server sees them (/healthz runs off the event loop)."""
    def read():
        with urllib.request.urlopen(URL.rstrip("/") + "/healthz", timeout=5) as answer:
            return json.load(answer)["queued"]
    return await asyncio.to_thread(read)


class Scenario(Exception):
    """A prerequisite failed; the rest of the scenario cannot run meaningfully."""


failures, measured = [], {"interactive_s": {}, "server_queued_s": {}, "page_queued_s": {}, "promotion_s": {}}
TARGETS = {"interactive_s": 5.0, "server_queued_s": 1.0}  # engineering goals (docs/hosting.md)
EXPECTED_ORDER = ["V1", "V2", "V4", "V6"]


def fail(check, **detail):
    failures.append({"check": check, **detail})
    log("FAILED", check=check, **detail)


async def queue_up(browser, name, tab="Overview"):
    """A new visitor opens the page and presses Start while both slots are taken."""
    context, page = await visitor(browser, name)
    before = await server_queue()
    clicked = await press_start(page, name, tab=tab)
    server_ack = await wait_until(lambda: _server_grew(before), 120, 20)
    measured["server_queued_s"][name] = None if server_ack is None else round(time.monotonic() - clicked, 2)
    page_ack = await wait_until(lambda: queue_number(page), 120, 50)
    measured["page_queued_s"][name] = None if page_ack is None else round(time.monotonic() - clicked, 2)
    if server_ack is None or page_ack is None:
        fail("start acknowledged", visitor=name, server=server_ack is not None, page=page_ack is not None)
    log("start acknowledged", visitor=name, server_queued_s=measured["server_queued_s"][name],
        page_shows_queue_s=measured["page_queued_s"][name], position=await queue_number(page),
        spectating=await visible(page, "you are watching a flight"))
    return context, page


async def main():
    async with async_playwright() as pw:
        browser = await pw.chromium.launch()
        try:
            await scenario(browser)
        except Scenario as exc:
            fail("prerequisite", detail=str(exc))
        finally:
            await browser.close()
    targets = {}
    for metric, limit in TARGETS.items():
        values = [v for v in measured[metric].values() if v is not None]
        worst = max(values) if values else None
        targets[metric] = {"target_max": limit, "worst": worst, "met": worst is not None and worst <= limit}
    summary = {"event": "summary", "result": "fail" if failures else "pass", "functional_failures": failures,
               "performance_targets": targets, "all_targets_met": all(t["met"] for t in targets.values()),
               "measured": measured, "websocket_bytes": dict(ws_bytes)}
    print(json.dumps(summary), flush=True)
    return 1 if failures else 0


async def scenario(browser):
    pilots = {}
    for name, tab in (("P1", "Overview"), ("P2", "Flight plots")):
        context, page = await visitor(browser, name)
        measured["interactive_s"][name] = page_ready[name]
        await press_start(page, name, DURATION, tab)
        pilots[name] = page
    for name, page in pilots.items():
        started = await wait_until(lambda: own_flight(page), 180)
        if started is None:
            raise Scenario(f"{name}'s flight did not start")
    log("two flights running")
    await asyncio.sleep(45)

    queued = {}
    for i in range(1, 6):
        name = f"V{i}"
        queued[name] = await queue_up(browser, name, tab="Flight plots" if i == 2 else "Overview")
        measured["interactive_s"][name] = page_ready[name]
    if await server_queue() != 5:
        raise Scenario(f"the server queue holds {await server_queue()} visitors, not 5")
    log("speeds", P1=await speed(pilots["P1"]), P2=await speed(pilots["P2"]))

    # V3 leaves the queue: V4 moves up.
    before = await queue_number(queued["V4"][1])
    try:
        await queued["V3"][1].get_by_role("button", name="Leave queue").click(timeout=60000)
    except Exception as exc:
        fail("leave queue", visitor="V3", error=str(exc)[:120])
    moved = await wait_until(lambda: _lower(queued["V4"][1], before), 30, 50)
    if moved is None:
        fail("queue moved up after leaving", visitor="V4")
    log("left queue", visitor="V3", v4_moved_s=moved, v4_position=await queue_number(queued["V4"][1]))

    # V5 closes the page without leaving: dropped once the page counts as gone.
    await queued["V5"][0].close()
    dropped = await wait_until(lambda: _server_is(3), 90, 250)
    if dropped is None:
        fail("closed page left the queue", visitor="V5", server_queue=await server_queue())
    log("closed page left the queue", visitor="V5", after_s=None if dropped is None else round(dropped, 1))

    # A late visitor while everything runs.
    context, late = await queue_up(browser, "V6")
    measured["interactive_s"]["V6"] = page_ready["V6"]

    # P1 stops; from then on every freed slot goes to the next visitor in line.
    # Queued visitors use the default (short) flight, so the line keeps moving
    # while P2's long flight runs.
    waiting = {"V1": queued["V1"][1], "V2": queued["V2"][1], "V4": queued["V4"][1], "V6": late}
    try:
        await pilots["P1"].get_by_role("button", name="Stop flight").click(timeout=120000)
    except Exception as exc:
        fail("stop flight", visitor="P1", error=str(exc)[:120])
    stopped, order = time.monotonic(), []
    while waiting and time.monotonic() - stopped < 1800:
        for name, page in list(waiting.items()):
            if await own_flight(page):
                order.append(name)
                measured["promotion_s"][name] = round(time.monotonic() - stopped, 1)
                log("promoted", visitor=name, after_stop_s=measured["promotion_s"][name])
                del waiting[name]
        await asyncio.sleep(.5)
    in_order = order == [name for name in EXPECTED_ORDER if name in order]
    complete = sorted(order) == sorted(EXPECTED_ORDER)
    log("promotion order", order=order, in_order=in_order, complete=complete, never_promoted=list(waiting))
    if not in_order:
        fail("promotions in queue order", order=order, expected=EXPECTED_ORDER)
    if not complete:
        fail("every queued visitor promoted", never_promoted=list(waiting))
    log("simulation speed", P2=await speed(pilots["P2"]))


async def _server_is(count):
    return (await server_queue()) == count


async def _server_grew(before):
    return (await server_queue()) > before


async def _lower(page, before):
    now = await queue_number(page)
    return now is not None and before is not None and now < before


if __name__ == "__main__":
    sys.exit(asyncio.run(main()))
