import json, math
G = json.load(open("out/gaussian_angles_1e9.json")); E = json.load(open("out/eisenstein_angles_1e9.json")); Q = json.load(open("out/sqrt2_angles_1e9.json"))
N = G["sets"]["primes"]["N"]
print("      m      m/sqrtN     K      Z[i]    Z[w]   Z[sqrt-2]   (±rel)")
for i, x in enumerate(G["sets"]["primes"]["Sigma2"]):
    if N / x["m"] < 20 or x["m"] < 30: continue
    v = [r["sets"]["primes"]["Sigma2"][i]["var"] / r["sets"]["primes"]["Sigma2"][i]["mean"] for r in (G, E, Q)]
    print(f"{x['m']:10.0f} {x['m']/math.sqrt(N):9.3f} {N/x['m']:8.0f}  " + "  ".join(f"{a:.3f}" for a in v) + f"   {math.sqrt(2*x['m']/N):.3f}")
print("\nStructure factor S(k) band means (k = phi-frequency):")
for i, b in enumerate(G["sets"]["primes"]["S"]):
    if i % 6: continue
    print(f"k~{b['k_mid']:10.0f}  " + "  ".join(f"{r['sets']['primes']['S'][i]['S']:.3f}" for r in (G, E, Q)) + f"   modes={b['n_modes']}")
