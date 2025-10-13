#ifndef REEDSOLOMON_H
#define REEDSOLOMON_H

/*
 * Costanti per l'algoritmo di Reed-Solomon (44, 26)
 * n = dimensione totale del blocco
 * k = dimensione del messaggio originale
 * n-k = numero di simboli di parita'
 * t = (n-k)/2 = capacita' di correzione
 */

// Dimensione totale del blocco (messaggio + parita')
#define RS_N 44

// Dimensione del messaggio originale
#define RS_K 26

// Numero di simboli di parita'
#define RS_T_PARITY (RS_N - RS_K)

/**
 * @brief Inizializza le tabelle del campo di Galois GF(2^8).
 *
 * Questa funzione DEVE essere chiamata una volta prima di utilizzare
 * qualsiasi altra funzione di codifica o decodifica.
 */
void initialize_reedsolomon();

/**
 * @brief Codifica un messaggio di 26 byte in un blocco codificato di 44 byte.
 *
 * @param message Puntatore a un array di 26 byte contenente il messaggio da codificare.
 * @param encoded_message Puntatore a un array di 44 byte dove verra' salvato il risultato.
 */
void encode_reedsolomon(unsigned char* message, unsigned char* encoded_message);

/**
 * @brief Decodifica un blocco di 44 byte e tenta di correggerlo.
 *
 * @param received_data Puntatore a un array di 44 byte contenente il blocco ricevuto.
 * @param decoded_message Puntatore a un array di 26 byte dove verra' salvato il messaggio corretto.
 * @return Il numero di errori corretti (da 0 a 9), oppure -1 se il blocco e' incorreggibile.
 */
int decode_reedsolomon(unsigned char* received_data, unsigned char* decoded_message);

#endif // REEDSOLOMON_H