"""Numerical illustrations of Example 2 (Python standard library, about two seconds). They prove nothing.

Figure 1: SARSA with the softmax policy on a ring of N states: "stay" pays 1, "move" pays 0 and leads to the next state,
gamma = 0.9, beta = 2.4. Every run starts at the self-consistent table in which all states have the same value.
The step at time k is 20/(k + 2000)^0.6. Writes the paths of the three state values to ringthree.tex.
Period: the mean dynamics of the values and the visit frequencies for steps of order 1/m on the ring of three states, in time log k.
"""
import math
import random

gamma, beta, steps, every = 0.9, 2.4, 100_000, 500


def average(row):
    """Probability of "stay" and the softmax average of the two action values."""
    p = 1/(1 + math.exp(-beta*(row[0] - row[1])))
    return p, p*row[0] + (1 - p)*row[1]


v = 0.0
for _ in range(2000):                                                    # the symmetric self-consistent table
    v = average([1 + gamma*v, gamma*v])[1]
print("symmetric value", round(v, 4))


def run(states, seed):
    rnd = random.Random(seed)
    q = [[1 + gamma*v, gamma*v] for _ in range(states)]
    s, a, path = 0, 0, []
    for k in range(steps + 1):
        if k % every == 0:
            path.append((k, [average(row)[1] for row in q]))
        s2 = s if a == 0 else (s + 1) % states
        a2 = 0 if rnd.random() < average(q[s2])[0] else 1
        q[s][a] += 20/(k + 2000)**0.6*((1 if a == 0 else 0) + gamma*q[s2][a2] - q[s][a])
        s, a = s2, a2
    return path


def draw(out, colour, points):
    line = "--".join("(%.3f,%.3f)" % (k/steps, y) for k, y in points)
    out.write("\\draw[%s,line width=0.5pt] %s;\n" % (colour, line))


with open("ringthree.tex", "w") as out:
    path = run(3, 1)
    for i, colour in enumerate(("linkblue", "orange!85!black", "teal!75!black")):
        draw(out, colour, [(k, values[i] - sum(values)/3) for k, values in path])


def flow(y):
    """Mean dynamics: q' = (law/freq)(T(q) - q), freq' = law - freq, where law is the stationary law of the policy of q."""
    q, freq = y[:6], y[6:]
    rows = [average(q[2*i:2*i + 2]) for i in range(3)]
    stay = [1/(1 - p) for p, _ in rows]                                  # mean number of steps before a state is left
    law = [w/sum(stay) for (p, _), m in zip(rows, stay) for w in (m*p, m*(1 - p))]
    target = [w for i in range(3) for w in (1 + gamma*rows[i][1], gamma*rows[(i + 1) % 3][1])]
    return [w/f*(t - x) for w, f, t, x in zip(law, freq, target, q)] + [w - f for w, f in zip(law, freq)]


def moved(y, h, d):
    return [a + h*b for a, b in zip(y, d)]


h, t, last, ups = 0.1, 0.0, 0.0, []                                      # Runge-Kutta method of order four
p = average([1 + gamma*v, gamma*v])[0]
y = [1.1 + gamma*v] + [gamma*v, 1 + gamma*v]*2 + [gamma*v] + [p/3, (1 - p)/3]*3
while t < 2500:
    k1 = flow(y)
    k2 = flow(moved(y, h/2, k1))
    k3 = flow(moved(y, h/2, k2))
    k4 = flow(moved(y, h, k3))
    y, t = [a + h/6*(b + 2*c + 2*d + e) for a, b, c, d, e in zip(y, k1, k2, k3, k4)], t + h
    values = [average(y[2*i:2*i + 2])[1] for i in range(3)]
    now = values[0] - sum(values)/3
    if last < 0 <= now:                                                  # the first value passes the mean upward
        ups.append(t - h*now/(now - last))
    last = now
print("period in log k:", [round(b - a, 2) for a, b in zip(ups, ups[1:])][-3:])
