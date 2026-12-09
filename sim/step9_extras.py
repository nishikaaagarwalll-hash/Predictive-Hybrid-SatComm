"""
Optional extras (one file): A) RL controller  B) cross-link coding. Compared with the step-8 final terminal.

B) Cross-link coding: every telemetry packet is sent on BOTH links (rate-1/2 repetition code across
   the laser and the radio). The first copy to arrive counts; the other is dropped. Stale radio copies
   (older than the deadline) are dropped so the slow radio queue cannot grow without limit.
   Coding bulk data across links is not simulated: the radio (~0.04-0.3 Mbps) is ~1000x slower than the
   laser, so radio parity could protect < 0.2 % of the bulk stream.

A) RL: tabular Q-learning learns the laser-rate choice that step 6 makes with a hand-made rule.
   state  = (forecast jitter bin, laser up?, bulk-queue bin)      action = how many rate steps below max
   reward = -(bulk MB waiting) * dt - fade_penalty * (new dropouts)
   Trained on randomly time-shifted / scaled copies of the step-3 jitter, tested on the 3 standard scenarios.
Run:  python sim/step9_extras.py      Out: results/step9_metrics.json
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import RES, Environment, Packet, load_cfg, make_traffic               # noqa: E402
from step6_predictive import PredictiveSimulator                                # noqa: E402
from step7_rf_assisted_acq import acq_times, aoa_sigma_deg, fused                # noqa: E402

cfg = load_cfg()
K = cfg["acquisition_model"]["derived"]["best_cone_k"]
MEAN_RF = cfg["acquisition_model"]["derived"]["mean_acq_s"]["RF-assisted, calibrated AoA"]
RL = dict(episodes=30, alpha=0.1, gamma=0.98, eps_start=0.2, eps_end=0.02, fade_penalty=20.0,
          sigma_bins_urad=[2, 3, 5, 8, 12], queue_bins_mb=[2, 20], n_actions=4, seed=3)


def with_step7(sim):
    sim.reacq_sampler = lambda s, t: float(acq_times(
        fused(aoa_sigma_deg(s.env.range_m[min(s.env.n - 1, int(t / s.env.dt))])), K, 1, s.rng)[0])
    sim.reacq_full = 2 * MEAN_RF
    return sim


class RLSimulator(PredictiveSimulator):
    def __init__(self, cfg, env, Q, eps=0.0, learn=False, rng=None, name="RL"):
        super().__init__(cfg, env, "kalman+bus", name)
        self.Q, self.eps, self.learn = Q, eps, learn
        self.g = rng or np.random.default_rng(0)
        self.prev = None
        self.prev_fades = 0

    def _state(self):
        sb = int(np.searchsorted(RL["sigma_bins_urad"], self.sig_fc * 1e6))
        qb = int(np.searchsorted(RL["queue_bins_mb"], sum(p.left for p in self.q["opt_bulk"]) / 1e6))
        return sb, int(self.opt_up), qb

    def choose_opt_rate(self, k):
        env = self.env
        self.sig_fc = self.forecast(k)
        self.fc_log[k] = self.sig_fc
        s = self._state()
        if self.learn and self.prev is not None:
            r = -self.backlog_bytes() / 1e6 * env.dt - RL["fade_penalty"] * (self.fades - self.prev_fades)
            ps, pa = self.prev
            self.Q[ps + (pa,)] += RL["alpha"] * (r + RL["gamma"] * self.Q[s].max() - self.Q[ps + (pa,)])
        self.prev_fades = self.fades
        a = int(self.g.integers(RL["n_actions"])) if self.g.random() < self.eps else int(np.argmax(self.Q[s]))
        self.prev = (s, a)
        rmax = env.opt_rate[k]
        if rmax <= 0:
            return 0.0, 0.0
        cands = sorted([r for r in env.rates if r <= rmax], reverse=True)
        r = cands[min(a, len(cands) - 1)]
        return r, env.prx_dBm[k] - env.preq_dBm(r)


class CodedSimulator(PredictiveSimulator):
    """Final terminal + telemetry repetition across both links."""

    def enqueue(self, p):
        if p.cls != "tm":
            return super().enqueue(p)
        tw = Packet("tm", p.size, p.t_gen, p.deadline)
        p.twin, tw.twin = tw, p
        self.q["opt_tm"].append(p)
        self.q["rf_tm"].append(tw)

    def _route(self, k):                        # no routing: one copy per link
        pass

    def _serve_queues(self, queues, budget, t):
        env = self.env
        for q in queues:
            while q and budget > 0:
                p = q[0]
                stale = q is self.q["rf_tm"] and t - p.t_gen > p.deadline and p.left == p.size
                if p.cls == "tm" and (p.twin.done or stale):
                    q.popleft()                 # twin already delivered, or radio copy is stale
                    continue
                if p.t_ready > t:
                    break
                sent = min(budget, p.left)
                p.left -= sent
                budget -= sent
                if p.left <= 0:
                    q.popleft()
                    p.done = True
                    if p.cls == "tm" and p.twin.done:
                        continue
                    if q is self.q["rf_tm"]:
                        self.tm_via_rf += 1
                    k = min(env.n - 1, int(t / env.dt))
                    self.delivered.append((p.cls, p.t_gen, t + env.dt + env.prop_s[k], p.deadline))
            if budget <= 0:
                break


def run(sim, env):
    arr = make_traffic(cfg, env)
    sim.count_generated(arr, None)
    return sim.run(arr)


def train_rl():
    g = np.random.default_rng(RL["seed"])
    Q = np.zeros((len(RL["sigma_bins_urad"]) + 1, 2, len(RL["queue_bins_mb"]) + 1, RL["n_actions"]))
    for ep in range(RL["episodes"]):
        eps = RL["eps_start"] + (RL["eps_end"] - RL["eps_start"]) * ep / (RL["episodes"] - 1)
        env = Environment(cfg, seed=int(g.integers(1e6)), event_scale=float(g.choice([1, 2, 3, 4])),
                          shift_s=float(g.uniform(0, 600)))
        sim = with_step7(RLSimulator(cfg, env, Q, eps=eps, learn=True, rng=g))
        r = run(sim, env)
        print(f"  episode {ep + 1:2d}/{RL['episodes']}  peak jitter {env.sigma.max()*1e6:5.1f} urad  "
              f"drops {r['optical_fades']}  bulk p99 {1e3*r['bulk']['latency_p99_s']:6.0f} ms", flush=True)
    return Q


def main():
    print("A) training the RL controller ...")
    Q = train_rl()
    res = {}
    for scen, sp in [(k, v) for k, v in cfg["sim"]["scenarios"].items() if not k.startswith("_")]:
        env = Environment(cfg, event_scale=sp["event_scale"])
        rows = [run(with_step7(PredictiveSimulator(cfg, env, "kalman+bus", "Final (step 8)")), env),
                run(with_step7(RLSimulator(cfg, env, Q, name="RL rate choice")), env)]
        res[scen] = rows
        print(f"\n=== {scen} ===\n{'':18s}{'drops':>6s}{'TM p99 ms':>10s}{'TM miss %':>10s}{'bulk mean ms':>13s}{'bulk p99 ms':>12s}{'laser Gbps':>11s}")
        for r in rows:
            print(f"{r['name']:18s}{r['optical_fades']:6d}{1e3*r['tm']['latency_p99_s']:10.1f}{100*r['tm']['deadline_miss_rate']:10.2f}"
                  f"{1e3*r['bulk']['latency_mean_s']:13.1f}{1e3*r['bulk']['latency_p99_s']:12.0f}{r['mean_opt_rate_Gbps']:11.2f}")
    print("\nB) cross-link coding (telemetry on both links) ...")
    cod = {}
    for scen, sp in [(k, v) for k, v in cfg["sim"]["scenarios"].items() if not k.startswith("_")]:
        env = Environment(cfg, event_scale=sp["event_scale"])
        rows = [res[scen][0], run(with_step7(CodedSimulator(cfg, env, "kalman+bus", "Coded TM (both links)")), env)]
        cod[scen] = rows
        print(f"=== {scen} ===  {'TM mean ms':>10s}{'TM p99 ms':>10s}{'TM max ms':>10s}{'TM miss %':>10s}{'AoI max s':>10s}{'bulk p99 ms':>12s}")
        for r, sim_name in zip(rows, ["Final (step 8)", "Coded TM"]):
            print(f"{sim_name:18s}{1e3*r['tm']['latency_mean_s']:10.1f}{1e3*r['tm']['latency_p99_s']:10.1f}"
                  f"{1e3*r['tm'].get('latency_max_s', float('nan')):10.1f}{100*r['tm']['deadline_miss_rate']:10.2f}"
                  f"{r['aoi_max_s']:10.2f}{1e3*r['bulk']['latency_p99_s']:12.0f}")
    pol = {f"sigma_bin{sb}_up{u}_q{qb}": int(np.argmax(Q[sb, u, qb])) for sb in range(Q.shape[0])
           for u in range(2) for qb in range(Q.shape[2]) if Q[sb, u, qb].any()}
    print("\nlearned policy (rate steps below max):", pol)
    json.dump({"rl": res, "rl_policy": pol, "coding": cod}, open(os.path.join(RES, "step9_metrics.json"), "w"), indent=2)


if __name__ == "__main__":
    main()
