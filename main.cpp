#include <stdio.h>
#include <string.h> // Per memcpy e memset
#include <time.h>   // Per srand
#include <stdlib.h> // Per rand

#include "reedsolomon.h"

// Funzione per stampare un array di unsigned char in formato esadecimale
void print_hex(const char* label, unsigned char* data, int len)
{
    printf("%s: ", label);
    for (int i = 0; i < len; i++)
    {
        printf("%02X ", data[i]);
    }
    printf("\n");
}

int main()
{
    // Messaggio originale di 26 byte
    unsigned char original_message[RS_K];
    unsigned char encoded_message[RS_N];
    unsigned char received_message[RS_N];
    unsigned char decoded_message[RS_N]; // Buffer per la correzione

    // Inizializza le tabelle e il polinomio generatore
    printf("1. Inizializzazione dell'algoritmo Reed-Solomon (44, 26)...\n");
    initialize_reedsolomon();
    printf("   Inizializzazione completata.\n\n");

    // Prepara un messaggio di esempio di 26 byte
    const char* text_message = "Questo e' un test lungo RS"; // 26 caratteri
    memcpy(original_message, text_message, RS_K);

    print_hex("Messaggio Originale (26 byte)", original_message, RS_K);
    printf("\n");

    // --- FASE DI CODIFICA ---
    printf("2. Codifica del messaggio...\n");
    encode_reedsolomon(original_message, encoded_message);
    print_hex("Blocco Codificato (44 byte)", encoded_message, RS_N);
    printf("\n");

    // Copia il blocco codificato per simularne la ricezione
    memcpy(received_message, encoded_message, RS_N);

    // --- SIMULAZIONE DI ERRORI ---
    // L'algoritmo puo' correggere fino a t = 18/2 = 9 errori.
    // Introduciamo 9 errori casuali, il massimo possibile.
    int num_errors_to_introduce = 9;
    printf("3. Simulazione di %d errori nel blocco trasmesso...\n", num_errors_to_introduce);

    srand(time(NULL)); // Inizializza il generatore di numeri casuali
    int used_pos[RS_N] = {0};
    for (int i = 0; i < num_errors_to_introduce; i++)
    {
        int error_pos;
        do {
            error_pos = rand() % RS_N; // Posizione casuale dell'errore
        } while (used_pos[error_pos]); // Assicura che la posizione non sia gia' stata usata
        used_pos[error_pos] = 1;

        unsigned char error_val = (rand() % 254) + 1; // Valore casuale dell'errore (non zero)

        printf("   -> Aggiunto errore alla posizione %d: %02X -> %02X\n",
               error_pos, received_message[error_pos], received_message[error_pos] ^ error_val);

        received_message[error_pos] ^= error_val; // Applica l'errore con uno XOR
    }
    print_hex("Blocco Ricevuto (con errori)", received_message, RS_N);
    printf("\n");

    // --- FASE DI DECODIFICA ---
    printf("4. Decodifica del blocco ricevuto...\n");
    memset(decoded_message, 0, RS_N);

    int errors_corrected = decode_reedsolomon(received_message, decoded_message);

    if (errors_corrected >= 0)
    {
        printf("   Decodifica riuscita! Numero di errori corretti: %d\n", errors_corrected);
        print_hex("Messaggio Decodificato (26 byte)", decoded_message, RS_K);

        // Verifica finale
        if (memcmp(original_message, decoded_message, RS_K) == 0)
        {
            printf("\nVERIFICA: SUCCESSO! Il messaggio decodificato corrisponde all'originale.\n");
        }
        else
        {
            printf("\nVERIFICA: FALLIMENTO! Il messaggio decodificato NON corrisponde all'originale.\n");
        }
    }
    else
    {
        printf("\nDecodifica fallita! Il blocco contiene troppi errori per essere corretto.\n");
    }

    return 0;
}