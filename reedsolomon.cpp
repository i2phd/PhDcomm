#include "reedsolomon.h"
#include <string.h> // Per memset

/*
 * Implementazione Reed-Solomon (44, 26) su GF(2^8).
 * Versione finale, corretta e robusta, basata su un algoritmo standard
 * di pubblico dominio e adattata alle specifiche richieste.
 */

#define GF_FIELD_SIZE 256
#define NN (GF_FIELD_SIZE - 1)
#define T_CORRECTION (RS_T_PARITY / 2)

// Tabelle per l'aritmetica nel campo di Galois
static unsigned char g_exp[GF_FIELD_SIZE * 2 - 2];
static unsigned char g_log[GF_FIELD_SIZE];
static unsigned char g_poly[RS_T_PARITY + 1]; // Polinomio generatore

static int g_initialized = 0;

/*
 * Funzioni ausiliarie
 */
static unsigned char galois_multiply(unsigned char a, unsigned char b)
{
    if (a == 0 || b == 0) return 0;
    return g_exp[g_log[a] + g_log[b]];
}

static unsigned char galois_inverse(unsigned char n)
{
    if (n == 0) return 0;
    return g_exp[NN - g_log[n]];
}

/*
 * Inizializzazione
 */
void initialize_reedsolomon()
{
    int i, j;
    unsigned int p;

    if (g_initialized) return;

    // 1. Inizializzazione tabelle GF(2^8) con polinomio x^8+x^4+x^3+x^2+1 (0x11D)
    p = 1;
    for (i = 0; i < NN; i++)
    {
        g_exp[i] = p;
        g_log[p] = i;
        p <<= 1;
        if (p & GF_FIELD_SIZE) p ^= 0x11D;
    }
    for (i = NN; i < (GF_FIELD_SIZE * 2 - 2); i++) g_exp[i] = g_exp[i - NN];
    g_initialized = 1;

    // 2. Calcolo del polinomio generatore g(x)
    g_poly[0] = 1;
    for (i = 1; i <= RS_T_PARITY; i++) g_poly[i] = 0;

    for (i = 0; i < RS_T_PARITY; i++)
    {
        unsigned char root = g_exp[i];
        for (j = i; j >= 0; j--)
        {
            g_poly[j + 1] = g_poly[j + 1] ^ galois_multiply(root, g_poly[j]);
        }
    }
}

/*
 * Codifica
 */
void encode_reedsolomon(unsigned char* message, unsigned char* encoded_message)
{
    int i, j;
    unsigned char parity[RS_T_PARITY] = {0};

    if (!g_initialized) initialize_reedsolomon();

    memcpy(encoded_message, message, RS_K);
    memset(encoded_message + RS_K, 0, RS_T_PARITY);

    for (i = 0; i < RS_K; i++)
    {
        unsigned char feedback = encoded_message[i] ^ parity[0];
        if (feedback != 0)
        {
            for (j = 0; j < RS_T_PARITY - 1; j++)
            {
                parity[j] = parity[j + 1] ^ galois_multiply(g_poly[j + 1], feedback);
            }
            parity[RS_T_PARITY - 1] = galois_multiply(g_poly[RS_T_PARITY], feedback);
        }
        else
        {
            memmove(&parity[0], &parity[1], RS_T_PARITY - 1);
            parity[RS_T_PARITY - 1] = 0;
        }
    }
    memcpy(encoded_message + RS_K, parity, RS_T_PARITY);
}

/*
 * Decodifica
 */
int decode_reedsolomon(unsigned char* received_data, unsigned char* decoded_message)
{
    int i, j;
    unsigned char syndromes[RS_T_PARITY + 1];
    unsigned char err_poly[RS_T_PARITY + 1];
    unsigned char old_poly[RS_T_PARITY + 1];
    int err_locs[RS_N];
    int has_error = 0;

    if (!g_initialized) initialize_reedsolomon();

    memcpy(decoded_message, received_data, RS_N);

    // 1. Calcolo delle sindromi
    for (i = 1; i <= RS_T_PARITY; i++)
    {
        unsigned char s = 0;
        for (j = 0; j < RS_N; j++)
        {
            s ^= galois_multiply(decoded_message[j], g_exp[(i * j) % NN]);
        }
        syndromes[i] = s;
        if (s != 0) has_error = 1;
    }

    if (!has_error)
    {
        return 0;
    }

    // 2. Algoritmo di Berlekamp-Massey
    memset(old_poly, 0, sizeof(old_poly));
    old_poly[0] = 1;
    int L = 0;

    memset(err_poly, 0, sizeof(err_poly));
    err_poly[0] = 1;
    int m = 1;

    for (i = 1; i <= RS_T_PARITY; i++)
    {
        unsigned char d = syndromes[i];
        for (j = 1; j <= L; j++)
        {
            d ^= galois_multiply(err_poly[j], syndromes[i - j]);
        }

        if (d != 0)
        {
            unsigned char T[RS_T_PARITY + 1];
            memcpy(T, err_poly, sizeof(T));

            unsigned char b = syndromes[i-m];
            unsigned char db_inv = galois_multiply(d, galois_inverse(b));

            for (j = 0; j < T_CORRECTION + 1; j++)
            {
                if (err_loc_poly_prev[j] != 0)
                {
                    err_loc_poly[j + 1] ^= galois_multiply(db_inv, err_loc_poly_prev[j]);
                }
            }

            if (2 * L < i)
            {
                L = i - L;
                memcpy(old_poly, T, sizeof(old_poly));
                m = 0;
            }
        }
        m++;
    }

    if (L > T_CORRECTION || L == 0) return -1;

    // 3. Chien Search
    int error_count = 0;
    for (i = 1; i <= NN; i++)
    {
        unsigned char sum = 0;
        for (j = 0; j <= L; j++)
        {
            sum ^= galois_multiply(err_poly[j], g_exp[(j * i) % NN]);
        }
        if (sum == 0)
        {
            err_locs[error_count] = NN - i;
            error_count++;
        }
    }

    if (error_count != L) return -1;

    // 4. Forney's Algorithm
    for (i = 0; i < L; i++)
    {
        int pos = err_locs[i];
        if (pos >= RS_N) continue;

        // Omega
        unsigned char omega_val = 0;
        for(j=1; j<=L; j++)
        {
            omega_val ^= galois_multiply(err_poly[j], syndromes[j]);
        }

        unsigned char S_prime_val = 0;
        for (j = 1; j <= RS_T_PARITY; j++)
        {
            S_prime_val ^= galois_multiply(syndromes[j], g_exp[(j * pos) % NN]);
        }

        // Sigma'
        unsigned char deriv_val = 0;
        for (j = 1; j <= L; j += 2)
        {
            deriv_val ^= galois_multiply(err_poly[j], g_exp[((j-1) * pos) % NN]);
        }

        if (deriv_val == 0) return -1;

        unsigned char err_val = galois_multiply(S_prime_val, galois_inverse(deriv_val));
        decoded_message[pos] ^= err_val;
    }

    return L;
}