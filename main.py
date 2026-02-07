import random
import secrets
import time
import matplotlib.pyplot as plt
from math import gcd
from sympy import nextprime
import tenseal as ts

# ============================================================
# Paillier
# ============================================================

def lcm(a, b):
    return abs(a * b) // gcd(a, b)

def generate_paillier_keypair(bits=2048):
    half = bits // 2

    p = nextprime(secrets.randbits(half))
    q = nextprime(secrets.randbits(half))
    while q == p:
        q = nextprime(secrets.randbits(half))

    n = p * q
    n_sq = n * n
    lam = lcm(p - 1, q - 1)
    g = n + 1

    def L(u):
        return (u - 1) // n

    u = pow(g, lam, n_sq)
    mu = pow(L(u), -1, n)

    return (n, g), (lam, mu)

def paillier_encrypt(pubkey, m):
    n, g = pubkey
    n_sq = n * n

    # r in Z*_n
    r = secrets.randbelow(n - 1) + 1
    while gcd(r, n) != 1:
        r = secrets.randbelow(n - 1) + 1

    # c = g^m * r^n mod n^2
    return (pow(g, m, n_sq) * pow(r, n, n_sq)) % n_sq

def paillier_decrypt(privkey, pubkey, c):
    lam, mu = privkey
    n, _ = pubkey
    n_sq = n * n

    u = pow(c, lam, n_sq)
    l = (u - 1) // n
    return (l * mu) % n

# Packing
def paillier_pack_vote(candidate_index: int, base: int) -> int:
    return pow(base, candidate_index)

def paillier_unpack_counts(total_plain: int, base: int, candidate_count: int):
    counts = []
    x = total_plain
    for _ in range(candidate_count):
        counts.append(x % base)
        x //= base
    return counts


# =========================
# BFV
# =========================

def create_bfv_context(poly_modulus_degree=8192, plain_modulus=1032193):
    ctx = ts.context(
        ts.SCHEME_TYPE.BFV,
        poly_modulus_degree=poly_modulus_degree,
        plain_modulus=plain_modulus
    )
    ctx.generate_galois_keys()
    ctx.generate_relin_keys()
    return ctx

def bfv_encrypt_vector(context, vec):
    return ts.bfv_vector(context, vec)

def bfv_decrypt_vector(enc_vec):
    return enc_vec.decrypt()


# =========================
# Voting Simulation Helpers
# =========================

def generate_votes(num_voters, num_candidates):
    return [random.randint(0, num_candidates - 1) for _ in range(num_voters)]

def encode_votes_onehot(votes, num_candidates):
    encoded = []
    for v in votes:
        vec = [0] * num_candidates
        vec[v] = 1
        encoded.append(vec)
    return encoded


# =========================
# Benchmark
# =========================

def main():
    voter_range = [1000, 2500, 5000, 7500, 10000]
    candidate_count = 6

    # Timings
    paillier_encrypt_times = []
    paillier_sum_times = []
    paillier_decrypt_times = []

    bfv_encrypt_times = []
    bfv_sum_times = []
    bfv_decrypt_times = []

    # --- Generate keys/contexts ONCE (critical for performance) ---
    PAILLIER_BITS = 2048
    paillier_pub, paillier_priv = generate_paillier_keypair(PAILLIER_BITS)
    n = paillier_pub[0]
    n_sq = n * n
    print("Paillier n bit-length:", n.bit_length())

    BASE = max(voter_range) + 1

    bfv_context = create_bfv_context(poly_modulus_degree=8192, plain_modulus=1032193)

    for NUM_VOTERS in voter_range:
        votes = generate_votes(NUM_VOTERS, candidate_count)
        encoded = encode_votes_onehot(votes, candidate_count)

        # -------------------
        # Paillier
        # -------------------
        start = time.time()
        paillier_cts = [paillier_encrypt(paillier_pub, paillier_pack_vote(v, BASE)) for v in votes]
        paillier_encrypt_times.append(time.time() - start)

        start = time.time()
        agg = 1
        for c in paillier_cts:
            agg = (agg * c) % n_sq
        paillier_sum_times.append(time.time() - start)

        start = time.time()
        total_plain = paillier_decrypt(paillier_priv, paillier_pub, agg)
        paillier_counts = paillier_unpack_counts(total_plain, BASE, candidate_count)
        paillier_decrypt_times.append(time.time() - start)


        # -------------------
        # BFV
        # -------------------
        start = time.time()
        bfv_cts = [bfv_encrypt_vector(bfv_context, vote_vec) for vote_vec in encoded]
        bfv_encrypt_times.append(time.time() - start)

        start = time.time()
        bfv_sum = bfv_cts[0]
        for vec in bfv_cts[1:]:
            bfv_sum += vec
        bfv_sum_times.append(time.time() - start)

        start = time.time()
        bfv_counts = bfv_decrypt_vector(bfv_sum)
        bfv_decrypt_times.append(time.time() - start)


    # =========================
    # Plot
    # =========================

    plt.figure(figsize=(16, 9))

    plt.subplot(1, 3, 1)
    plt.plot(voter_range, paillier_encrypt_times, marker='o', label='Paillier (2048, packed) - Encryption', color='skyblue')
    plt.plot(voter_range, bfv_encrypt_times, marker='s', label='BFV (8192) - Encryption', color='salmon')
    for x, y in zip(voter_range, paillier_encrypt_times):
        plt.text(x, y, f"{y:.2f}", ha='center', va='bottom', fontsize=8)
    for x, y in zip(voter_range, bfv_encrypt_times):
        plt.text(x, y, f"{y:.2f}", ha='center', va='bottom', fontsize=8)
    plt.xlabel('Number of voters')
    plt.ylabel('Time (seconds)')
    plt.title('Encryption Time')
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.legend()

    plt.subplot(1, 3, 2)
    plt.plot(voter_range, paillier_sum_times, marker='o', label='Paillier (2048, packed) - Summation', color='skyblue')
    plt.plot(voter_range, bfv_sum_times, marker='s', label='BFV (8192) - Summation', color='salmon')
    for x, y in zip(voter_range, paillier_sum_times):
        plt.text(x, y, f"{y:.4f}", ha='center', va='bottom', fontsize=8)
    for x, y in zip(voter_range, bfv_sum_times):
        plt.text(x, y, f"{y:.4f}", ha='center', va='bottom', fontsize=8)
    plt.xlabel('Number of voters')
    plt.ylabel('Time (seconds)')
    plt.title('Summation Time')
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.legend()

    plt.subplot(1, 3, 3)
    plt.plot(voter_range, paillier_decrypt_times, marker='o', label='Paillier (2048, packed) - Decryption', color='skyblue')
    plt.plot(voter_range, bfv_decrypt_times, marker='s', label='BFV (8192) - Decryption', color='salmon')
    for x, y in zip(voter_range, paillier_decrypt_times):
        plt.text(x, y, f"{y:.4f}", ha='center', va='bottom', fontsize=8)
    for x, y in zip(voter_range, bfv_decrypt_times):
        plt.text(x, y, f"{y:.4f}", ha='center', va='bottom', fontsize=8)
    plt.xlabel('Number of voters')
    plt.ylabel('Time (seconds)')
    plt.title('Decryption Time')
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.legend()

    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
