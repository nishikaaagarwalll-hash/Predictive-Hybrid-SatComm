"""
Shared simulator core for steps 4-8 (baselines, latency-aware controller, predictive handover, ...).

Everything physical comes from earlier steps through project_config.json and results/:
  step 2  optical margin vs range, P_fade formula, RF fallback rate, re-acquisition times
  step 3  sigma(t) of the residual pointing jitter (results/step3_jitter_20Hz.csv)

Time-stepped at dt (10 ms). At every step the environment gives:
  range, optical rate (rate-adaptive), optical margin M, jitter sigma, an instantaneous pointing
  error sample theta_e ~ Rayleigh(sigma), the instantaneous margin m = M + pointing loss, a noisy
  *measured* margin (what a threshold controller can see), the RF rate and the propagation delay.

A policy decides each step which link carries data ("opt" or "rf"). The simulator handles
fades (m < 0 -> optical link lost -> re-acquisition), switching delays, queues, retransmissions
and computes the metrics: throughput, latency mean / p99, deadline-miss rate, AoI, availability,
switch count.
"""
import csv
import json
import os
from collections import deque

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
C0, H = 299_792_458.0, 6.62607015e-34


def load_cfg():
    return json.load(open(os.path.join(ROOT, "project_config.json")))


# -----------------------------------------------------------------------------
# Environment (physics) - identical for every policy so comparisons are fair
# -----------------------------------------------------------------------------
class Environment:
    def __init__(self, cfg, seed=None, event_scale=1.0, shift_s=0.0):
        s, op, rf = cfg["sim"], cfg["optical"], cfg["rf_fallback"]
        self.dt = s["dt_s"]
        self.n = int(round(s["duration_s"] / self.dt))
        self.t = np.arange(self.n) * self.dt
        rng = np.random.default_rng(s["seed"] if seed is None else seed)
        self.rng = rng

        # range profile and propagation delay
        self.range_m = np.linspace(s["range_start_m"], s["range_end_m"], self.n)
        self.prop_s = self.range_m / C0

        # optical: received power scales as 1/R^2 from the step-2 value at 1000 km
        prx = op["derived"]["prx_dBm_1000km"] - 20 * np.log10(self.range_m / 1e6)
        ppb, lam = op["rx_sensitivity_photons_per_bit"], op["wavelength_m"]
        preq = lambda r: 10 * np.log10(ppb * H * C0 / lam * r * 1e3)
        self.prx_dBm, self.preq_dBm = prx, preq
        self.rates = sorted(op["data_rates_bps"])
        rates = sorted(op["data_rates_bps"])
        self.opt_rate = np.zeros(self.n)
        self.opt_margin = np.zeros(self.n)
        for r in rates:                      # highest standard rate keeping the required margin
            ok = prx - preq(r) >= op["required_margin_db"]
            self.opt_rate[ok] = r
            self.opt_margin[ok] = (prx - preq(r))[ok]
        self.theta0 = op["derived"]["theta0_half_rad"]

        # RF fallback rate (boresight), scales as 1/R^2
        r1000 = rf["derived"]["rate_bps_1000km_boresight"]
        self.rf_rate = r1000 * (1e6 / self.range_m) ** 2

        # jitter sigma(t) from step 3, held between 50 ms samples, looped if shorter
        jt, js = [], []
        with open(os.path.join(RES, "step3_jitter_20Hz.csv")) as fh:
            for row in csv.DictReader(fh):
                jt.append(float(row["t_s"]))
                js.append(float(row["sigma_rad"]))
        jt, js = np.array(jt) - jt[0], np.array(js)
        idx = np.searchsorted(jt, self.t % (jt[-1] + 0.05), side="right") - 1
        self.sigma = js[np.clip(idx, 0, len(js) - 1)]
        self.shift_s = shift_s                    # RL training: move the events in time (np.roll)
        if shift_s:
            self.sigma = np.roll(self.sigma, int(round(shift_s / self.dt)))
        if event_scale != 1.0:                    # stress test: amplify the vibration events only
            q = np.median(self.sigma)
            self.sigma = q + event_scale * np.maximum(self.sigma - q, 0)

        # instantaneous pointing error (2-axis Gaussian -> Rayleigh radius) and margins
        theta = self.sigma * np.sqrt(rng.standard_normal(self.n) ** 2 + rng.standard_normal(self.n) ** 2)
        ploss_db = -2 * theta ** 2 / self.theta0 ** 2 * 10 / np.log(10)
        self.ploss_db = ploss_db
        self.inst_margin = self.opt_margin + ploss_db
        self.meas_margin = self.inst_margin + s["margin_meas_noise_db"] * rng.standard_normal(self.n)
        self.opt_rate[self.opt_margin <= 0] = 0.0

        # re-acquisition: spiral scan, target uniformly placed in the cone -> uniform(0, full scan)
        self.reacq_full_rf = 2 * op["derived"]["acq_mean_time_rf_s"]
        self.reacq_full_cold = 2 * op["derived"]["acq_mean_time_cold_s"]

    def p_fade(self, sigma, margin_db):
        """Step-2 formula: probability that the pointing loss exceeds the margin."""
        th = self.theta0 * np.sqrt(np.maximum(margin_db, 0) * np.log(10) / 20)
        return np.exp(-th ** 2 / (2 * np.maximum(sigma, 1e-12) ** 2))


# -----------------------------------------------------------------------------
# Traffic
# -----------------------------------------------------------------------------
class Packet:
    __slots__ = ("cls", "size", "left", "t_gen", "deadline", "t_ready", "_route", "twin", "done")

    def __init__(self, cls, size, t_gen, deadline):
        self.cls, self.size, self.left = cls, size, size
        self.t_gen, self.deadline, self.t_ready = t_gen, deadline, t_gen
        self._route = None
        self.twin, self.done = None, False


def make_traffic(cfg, env):
    tr, rng = cfg["sim"]["traffic"], np.random.default_rng(cfg["sim"]["seed"] + 100)
    arrivals = [[] for _ in range(env.n)]
    tm = tr["telemetry"]
    for tg in np.arange(0, env.t[-1], tm["interval_s"]):
        arrivals[int(tg / env.dt)].append(Packet("tm", tm["size_bytes"], tg, tm["deadline_s"]))
    bk = tr["bulk"]
    lam = bk["mean_rate_bps"] / 8 / bk["size_bytes"]          # chunks per second
    tg = 0.0
    while True:
        tg += rng.exponential(1 / lam)
        if tg >= env.t[-1]:
            break
        arrivals[int(tg / env.dt)].append(Packet("bulk", bk["size_bytes"], tg, bk["deadline_s"]))
    return arrivals


# -----------------------------------------------------------------------------
# Simulator
# -----------------------------------------------------------------------------
class Simulator:
    """policy(sim, k) -> "opt" or "rf" ; scheduler(sim, link) -> list of queues to serve in order."""

    def __init__(self, cfg, env, policy, has_rf=True, has_opt=True, rf_assisted_acq=True,
                 scheduler=None, name="policy"):
        self.cfg, self.env, self.policy, self.name = cfg, env, policy, name
        self.has_rf, self.has_opt, self.rf_assisted = has_rf, has_opt, rf_assisted_acq
        s = cfg["sim"]
        self.switch_delay, self.arq = s["switch_delay_s"], s["arq_timeout_s"]
        self.buf_limit = s["buffer_limit_bytes"]
        self.queues = {"tm": deque(), "bulk": deque()}
        self.fifo = deque()                       # used by the default single-FIFO scheduler
        self.scheduler = scheduler
        self.rng = np.random.default_rng(s["seed"] + 7)
        # state
        self.active = "opt" if has_opt else "rf"
        self.opt_up = has_opt                     # optical tracking/acquired
        self.reacq_until = 0.0
        self.switch_until = 0.0
        self.delivered = []                       # (cls, t_gen, t_del, deadline)
        self.dropped = []                         # (cls, t_gen)
        self.log_active = np.zeros(env.n, dtype=np.int8)   # 1 opt, 0 rf, -1 none
        self.log_queue = np.zeros(env.n)
        self.switches = 0
        self.fades = 0
        self.fade_t = -np.inf                     # time of the last optical fade (re-acq start)
        self.reacq_full = env.reacq_full_rf if (has_rf and rf_assisted_acq) else env.reacq_full_cold
        self.reacq_sampler = None                 # step 7: callable(sim, t) -> acquisition time

    def reacq_time(self, t):
        """Time to find the partner again after a dropout. Steps 4-6: uniform over one full spiral
        scan of the step-2 cone. Step 7 plugs in a Monte-Carlo model (reacq_sampler)."""
        if self.reacq_sampler is not None:
            return self.reacq_sampler(self, t)
        return self.rng.uniform(0, self.reacq_full)

    # --- queue helpers ------------------------------------------------------
    def backlog_bytes(self):
        if self.scheduler is None:
            return sum(p.left for p in self.fifo)
        return sum(p.left for q in self.queues.values() for p in q)

    def enqueue(self, p):
        if p.cls == "bulk" and self.backlog_bytes() + p.size > self.buf_limit:
            self.dropped.append((p.cls, p.t_gen))
            return
        if self.scheduler is None:
            self.fifo.append(p)
        else:
            self.queues[p.cls].append(p)

    def order(self, link):
        if self.scheduler is None:
            return [self.fifo]
        return self.scheduler(self, link)

    # --- main loop ----------------------------------------------------------
    def run(self, arrivals):
        env, dt = self.env, self.env.dt
        for k in range(env.n):
            t = env.t[k]
            for p in arrivals[k]:
                self.enqueue(p)

            # optical fade: tracking lost if instantaneous margin < 0 (any time the terminal is tracking)
            if self.has_opt and self.opt_up and env.inst_margin[k] < 0:
                self.fades += 1
                self.opt_up = False
                self.fade_t = t
                self.reacq_until = t + self.reacq_time(t)
                if self.active == "opt":
                    self._abort_in_flight(t)
            if self.has_opt and not self.opt_up and t >= self.reacq_until:
                self.opt_up = True

            # policy decision
            want = self.policy(self, k)
            if want == "opt" and not (self.has_opt and self.opt_up):
                want = "rf" if self.has_rf else "none"
            if want == "rf" and not self.has_rf:
                want = "none"
            if want != self.active and want != "none":
                if self.active in ("opt", "rf"):
                    self.switches += 1
                self.active = want
                self.switch_until = t + self.switch_delay
            elif want == "none":
                self.active = "none"

            # transmit
            if self.active != "none" and t >= self.switch_until:
                rate = env.opt_rate[k] if self.active == "opt" else env.rf_rate[k]
                self._serve(rate * dt / 8, t, self.active)
            self.log_active[k] = {"opt": 1, "rf": 0, "none": -1}[self.active]
            self.log_queue[k] = self.backlog_bytes()
        return self.metrics()

    def _abort_in_flight(self, t):
        """Packet partly sent when the link drops is lost: resend it in full after an ARQ timeout."""
        for q in self.order("opt"):
            if q and q[0].left < q[0].size:
                q[0].left = q[0].size
                q[0].t_ready = t + self.arq

    def _serve(self, budget, t, link):
        self._serve_queues(self.order(link), budget, t)

    def _serve_queues(self, queues, budget, t):
        env = self.env
        for q in queues:
            while q and budget > 0:
                p = q[0]
                if p.t_ready > t:
                    break
                sent = min(budget, p.left)
                p.left -= sent
                budget -= sent
                if p.left <= 0:
                    q.popleft()
                    k = min(env.n - 1, int(t / env.dt))
                    self.delivered.append((p.cls, p.t_gen, t + env.dt + env.prop_s[k], p.deadline))
            if budget <= 0:
                break

    # --- metrics ------------------------------------------------------------
    def metrics(self):
        env = self.env
        T_end = env.t[-1]
        horizon = T_end - 10.0                    # ignore packets generated in the last 10 s
        out = {"name": self.name}
        for cls in ("tm", "bulk"):
            d = [(g, dl, ddl) for c, g, dl, ddl in self.delivered if c == cls and g < horizon]
            lat = np.array([dl - g for g, dl, _ in d]) if d else np.array([np.nan])
            on_time = sum(1 for g, dl, ddl in d if dl - g <= ddl)
            gen = self._generated.get(cls, 0)
            out[cls] = {
                "generated": gen, "delivered": len(d),
                "latency_mean_s": float(np.nanmean(lat)), "latency_p99_s": float(np.nanpercentile(lat, 99)),
                "latency_max_s": float(np.nanmax(lat)),
                "deadline_miss_rate": float(1 - on_time / gen) if gen else float("nan"),
            }
        # Age of Information of telemetry (time-average of t - generation time of freshest delivered)
        tm = sorted((dl, g) for c, g, dl, _ in self.delivered if c == "tm")
        grid = env.t[env.t < horizon]
        aoi = np.full(grid.size, np.nan)
        j, fresh = 0, -np.inf
        for i, tt in enumerate(grid):
            while j < len(tm) and tm[j][0] <= tt:
                fresh = max(fresh, tm[j][1]); j += 1
            aoi[i] = tt - fresh if np.isfinite(fresh) else np.nan
        bits = sum(self.cfg["sim"]["traffic"][("telemetry" if c == "tm" else "bulk")]["size_bytes"] * 8
                   for c, g, dl, _ in self.delivered if g < horizon)
        out.update({
            "throughput_Mbps": bits / horizon / 1e6,
            "aoi_mean_s": float(np.nanmean(aoi)), "aoi_max_s": float(np.nanmax(aoi)),
            "optical_share": float(np.mean(self.log_active == 1)),
            "outage_share": float(np.mean(self.log_active == -1)),
            "switches": self.switches, "optical_fades": self.fades,
            "dropped_chunks": len(self.dropped),
        })
        return out

    def count_generated(self, arrivals, horizon):
        if horizon is None:
            horizon = self.env.t[-1] - 10.0
        self._generated = {"tm": 0, "bulk": 0}
        for lst in arrivals:
            for p in lst:
                if p.t_gen < horizon:
                    self._generated[p.cls] += 1


# -----------------------------------------------------------------------------
# Step-4 fixed-threshold policy (shared so later steps compare against the same baseline)
# -----------------------------------------------------------------------------
def make_threshold_policy(cfg):
    tp = cfg["sim"]["threshold_policy"]

    def threshold(sim, k):
        """Fixed-threshold hybrid with hysteresis on the measured optical margin."""
        st = sim.__dict__.setdefault("_th", {"below": 0, "above_since": None, "mode": "opt", "ema": None})
        a = sim.env.dt / tp["smoothing_s"]                       # RSSI-style smoothing of the measurement
        raw = sim.env.meas_margin[k]
        st["ema"] = raw if st["ema"] is None else (1 - a) * st["ema"] + a * raw
        m = st["ema"] if sim.opt_up else -99.0
        t = sim.env.t[k]
        if st["mode"] == "opt":
            st["below"] = st["below"] + 1 if m < tp["down_db"] else 0
            if st["below"] >= tp["down_count"] or not sim.opt_up:
                st["mode"], st["above_since"] = "rf", None
        else:
            if sim.opt_up and m > tp["up_db"]:
                st["above_since"] = t if st["above_since"] is None else st["above_since"]
                if t - st["above_since"] >= tp["up_hold_s"]:
                    st["mode"], st["below"] = "opt", 0
            else:
                st["above_since"] = None
        return st["mode"]
    return threshold


# -----------------------------------------------------------------------------
# Expected delay (step 5 novelty 1): E[delay] = queue + transmission + P(loss) x (reacq + retx)
# -----------------------------------------------------------------------------
def expected_delay(sim, k, link, ahead_bytes, size_bytes, sigma_est, use_risk=True, rate=None, margin=None):
    """Expected time until a packet of size_bytes, with ahead_bytes queued in front of it on
    `link`, is delivered. Uses only what the terminal knows: link budget (rate, margin), the
    fine-pointing sensor's residual error sigma_est, and its own re-acquisition state."""
    env, dt = sim.env, sim.env.dt
    t = env.t[k]
    if link == "rf":
        return dt + (ahead_bytes + size_bytes) * 8 / env.rf_rate[k] + env.prop_s[k]
    rate = env.opt_rate[k] if rate is None else rate
    margin = env.opt_margin[k] if margin is None else margin
    if rate <= 0:
        return np.inf
    wait = 0.0
    if not sim.opt_up:                        # still scanning: remaining time ~ uniform -> mean half
        wait = max(sim.reacq_full - (t - sim.fade_t), 0.0) / 2
    tx = (ahead_bytes + size_bytes) * 8 / rate
    d = dt + wait + tx + env.prop_s[k]
    if use_risk:
        p = env.p_fade(sigma_est, margin)                     # per 10 ms sample (step 2 formula)
        n = max(1.0, np.ceil(tx / dt))
        p_loss = 1 - (1 - p) ** n
        d += p_loss * (sim.reacq_full / 2 + sim.arq)          # lost -> re-acquire + resend
    return d


class DualLinkSimulator(Simulator):
    """Both links work at the same time (they are separate radios). Bulk always uses the laser.
    Every telemetry packet that has not started yet is (re)routed each step to the link with the
    smaller expected delay. router = function(sim, k, ahead_opt, ahead_rf, pkt) -> "opt" | "rf"."""

    def __init__(self, cfg, env, router, name="dual", sigma_smoothing_s=0.1):
        super().__init__(cfg, env, policy=None, name=name)
        self.router = router
        self.q = {"opt_tm": deque(), "rf_tm": deque(), "opt_bulk": deque()}
        self.sig_a = env.dt / sigma_smoothing_s
        self.sigma_est = None
        self.reroutes = 0
        self.tm_via_rf = 0
        self.rate_log = np.zeros(env.n)
        self.cur_rate, self.cur_margin = 0.0, 0.0

    def choose_opt_rate(self, k):
        """Step 5: rate-adaptive to the link budget only (highest rate with >= required margin)."""
        return self.env.opt_rate[k], self.env.opt_margin[k]

    def risk_sigma(self, k):
        """Sigma used in the P(loss) term. Step 5: the smoothed sensor value. Step 6 overrides this."""
        return self.sigma_est

    def backlog_bytes(self):
        return sum(p.left for q in self.q.values() for p in q)

    def enqueue(self, p):
        if p.cls == "bulk":
            if self.backlog_bytes() + p.size > self.buf_limit:
                self.dropped.append((p.cls, p.t_gen))
            else:
                self.q["opt_bulk"].append(p)
        else:
            p._route = None
            self.q["opt_tm"].append(p)            # routed properly in _route() this step

    def _route(self, k):
        pool = []
        for name in ("opt_tm", "rf_tm"):
            keep = deque()
            for p in self.q[name]:
                (keep if p.left < p.size else pool).append(p)   # started packets stay put
            self.q[name] = keep
        pool.sort(key=lambda p: p.t_gen)
        ahead = {"opt_tm": sum(p.left for p in self.q["opt_tm"]),
                 "rf_tm": sum(p.left for p in self.q["rf_tm"])}
        for p in pool:
            link = self.router(self, k, ahead["opt_tm"], ahead["rf_tm"], p)
            name = link + "_tm"
            if p._route is not None and p._route != name:
                self.reroutes += 1
            p._route = name
            self.q[name].append(p)
            ahead[name] += p.left

    def run(self, arrivals):
        env, dt = self.env, self.env.dt
        for k in range(env.n):
            t = env.t[k]
            s = env.sigma[k]
            self.sigma_est = s if self.sigma_est is None else (1 - self.sig_a) * self.sigma_est + self.sig_a * s
            for p in arrivals[k]:
                self.enqueue(p)
            self.cur_rate, self.cur_margin = self.choose_opt_rate(k)
            self.rate_log[k] = self.cur_rate
            if self.opt_up and self.cur_margin + env.ploss_db[k] < 0:
                self.fades += 1
                self.opt_up = False
                self.fade_t = t
                self.reacq_until = t + self.reacq_time(t)
                for q in (self.q["opt_tm"], self.q["opt_bulk"]):
                    if q and q[0].left < q[0].size:
                        q[0].left, q[0].t_ready = q[0].size, t + self.arq
            if not self.opt_up and t >= self.reacq_until:
                self.opt_up = True
            self._route(k)
            if self.opt_up and self.cur_rate > 0:
                self._serve_queues([self.q["opt_tm"], self.q["opt_bulk"]], self.cur_rate * dt / 8, t)
            n0 = len(self.delivered)
            self._serve_queues([self.q["rf_tm"]], env.rf_rate[k] * dt / 8, t)
            self.tm_via_rf += len(self.delivered) - n0
            self.log_active[k] = 1 if self.opt_up else 0
            self.log_queue[k] = self.backlog_bytes()
        out = self.metrics()
        out["switches"] = self.reroutes
        out["tm_via_rf_share"] = self.tm_via_rf / max(1, sum(1 for d in self.delivered if d[0] == "tm"))
        out["mean_opt_rate_Gbps"] = float(np.mean(self.rate_log[self.log_active == 1])) / 1e9
        return out


def make_router(use_risk=True):
    """Step 5 telemetry router: send each packet on the link with the smaller E[delay]."""
    def router(sim, k, ahead_opt, ahead_rf, p):
        sig = sim.risk_sigma(k)
        e_opt = expected_delay(sim, k, "opt", ahead_opt, p.left, sig, use_risk, sim.cur_rate, sim.cur_margin)
        e_rf = expected_delay(sim, k, "rf", ahead_rf, p.left, sig, use_risk)
        return "opt" if e_opt <= e_rf else "rf"
    return router
