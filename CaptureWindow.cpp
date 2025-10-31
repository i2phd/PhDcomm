#include <windows.h>
#include <iostream>

// Prototipo della funzione helper per salvare l'HBITMAP in un file.
bool SaveBitmapToFile(HBITMAP hBitmap, HDC hDC, const char* filePath);

/**
 * @brief Cattura l'immagine del contenuto di una finestra e la salva in un file BMP.
 *
 * @param windowTitle Il titolo della finestra da catturare. Se NULL, cattura l'intero desktop.
 * @param filePath Il percorso del file .BMP in cui salvare l'immagine.
 * @return true se la cattura e il salvataggio hanno successo, altrimenti false.
 */
bool CaptureWindow(const wchar_t* windowTitle, const char* filePath) {
    // 1. Ottenere l'handle (HWND) della finestra tramite il suo titolo.
    HWND hWnd = FindWindowW(NULL, windowTitle);
    if (hWnd == NULL) {
        // Se non troviamo una finestra con quel titolo, proviamo a catturare l'intero desktop.
        hWnd = GetDesktopWindow();
        if (hWnd == NULL) {
            std::cerr << "Errore: Impossibile ottenere l'handle della finestra del desktop." << std::endl;
            return false;
        }
        std::cout << "Finestra non trovata, cattura dell'intero schermo in corso..." << std::endl;
    }

    // 2. Ottenere le dimensioni dell'area client della finestra.
    RECT clientRect;
    GetClientRect(hWnd, &clientRect);
    int width = clientRect.right - clientRect.left;
    int height = clientRect.bottom - clientRect.top;

    // 3. Ottenere il Device Context (DC) della finestra.
    // Il DC è come una "tela" su cui si può disegnare o da cui si possono leggere i pixel.
    HDC hWindowDC = GetDC(hWnd);
    if (hWindowDC == NULL) {
        std::cerr << "Errore: GetDC fallito." << std::endl;
        return false;
    }

    // 4. Creare un Device Context in memoria (Memory DC) compatibile con quello della finestra.
    // Questo DC esisterà solo nella RAM e servirà come destinazione per la nostra copia.
    HDC hMemoryDC = CreateCompatibleDC(hWindowDC);
    if (hMemoryDC == NULL) {
        std::cerr << "Errore: CreateCompatibleDC fallito." << std::endl;
        ReleaseDC(hWnd, hWindowDC);
        return false;
    }

    // 5. Creare una bitmap (HBITMAP) compatibile con il DC della finestra.
    // Questa bitmap sarà la nostra immagine vera e propria, ma ancora vuota.
    HBITMAP hBitmap = CreateCompatibleBitmap(hWindowDC, width, height);
    if (hBitmap == NULL) {
        std::cerr << "Errore: CreateCompatibleBitmap fallito." << std::endl;
        DeleteDC(hMemoryDC);
        ReleaseDC(hWnd, hWindowDC);
        return false;
    }

    // 6. Selezionare la nostra bitmap nel Memory DC.
    // Da questo momento, tutto ciò che viene "disegnato" sul Memory DC finirà sulla nostra bitmap.
    HBITMAP hOldBitmap = (HBITMAP)SelectObject(hMemoryDC, hBitmap);

    // 7. Copiare i dati grafici dal DC della finestra al nostro Memory DC.
    // BitBlt (Bit Block Transfer) esegue una copia pixel per pixel.
    if (!BitBlt(hMemoryDC, 0, 0, width, height, hWindowDC, 0, 0, SRCCOPY)) {
        std::cerr << "Errore: BitBlt fallito." << std::endl;
        SelectObject(hMemoryDC, hOldBitmap); // Ripristina la bitmap originale
        DeleteObject(hBitmap);
        DeleteDC(hMemoryDC);
        ReleaseDC(hWnd, hWindowDC);
        return false;
    }

    // Ripristina la bitmap originale nel Memory DC prima di usare hBitmap
    SelectObject(hMemoryDC, hOldBitmap);

    // 8. Salvare la bitmap su file.
    bool success = SaveBitmapToFile(hBitmap, hWindowDC, filePath);

    // 9. Pulizia delle risorse GDI create (FONDAMENTALE!)
    DeleteObject(hBitmap);
    DeleteDC(hMemoryDC);
    ReleaseDC(hWnd, hWindowDC);

    return success;
}

/**
 * @brief Salva un handle a una bitmap (HBITMAP) in un file con formato BMP.
 */
bool SaveBitmapToFile(HBITMAP hBitmap, HDC hDC, const char* filePath) {
    BITMAP bmp;
    // Ottiene le informazioni sulla bitmap (dimensioni, profondità di colore, ecc.)
    if (GetObject(hBitmap, sizeof(BITMAP), &bmp) == 0) {
        std::cerr << "Errore: GetObject fallito." << std::endl;
        return false;
    }

    BITMAPFILEHEADER bmfHeader;
    BITMAPINFOHEADER biHeader;

    biHeader.biSize = sizeof(BITMAPINFOHEADER);
    biHeader.biWidth = bmp.bmWidth;
    biHeader.biHeight = bmp.bmHeight;
    biHeader.biPlanes = 1;
    biHeader.biBitCount = 32; // 32 bit per pixel per semplicità (nessuna palette)
    biHeader.biCompression = BI_RGB;
    biHeader.biSizeImage = 0; // Può essere 0 per BI_RGB
    biHeader.biXPelsPerMeter = 0;
    biHeader.biYPelsPerMeter = 0;
    biHeader.biClrUsed = 0;
    biHeader.biClrImportant = 0;

    // Calcola la dimensione dei dati dei pixel
    DWORD dwBmpSize = ((bmp.bmWidth * biHeader.biBitCount + 31) / 32) * 4 * bmp.bmHeight;
    HANDLE hDIB = GlobalAlloc(GHND, dwBmpSize);
    char* lpbitmap = (char*)GlobalLock(hDIB);

    // Estrae i dati dei pixel dalla HBITMAP
    GetDIBits(hDC, hBitmap, 0, (UINT)bmp.bmHeight, lpbitmap, (BITMAPINFO*)&biHeader, DIB_RGB_COLORS);

    // Apri il file per la scrittura
    HANDLE hFile = CreateFileA(filePath, GENERIC_WRITE, 0, NULL, CREATE_ALWAYS, FILE_ATTRIBUTE_NORMAL, NULL);
    if (hFile == INVALID_HANDLE_VALUE) {
        std::cerr << "Errore: Impossibile creare il file " << filePath << std::endl;
        GlobalUnlock(hDIB);
        GlobalFree(hDIB);
        return false;
    }

    DWORD dwSizeOfDIB = dwBmpSize + sizeof(BITMAPFILEHEADER) + sizeof(BITMAPINFOHEADER);

    // Popola l'header del file BMP
    bmfHeader.bfOffBits = (DWORD)sizeof(BITMAPFILEHEADER) + (DWORD)sizeof(BITMAPINFOHEADER);
    bmfHeader.bfSize = dwSizeOfDIB;
    bmfHeader.bfType = 0x4D42; // "BM"

    DWORD dwBytesWritten = 0;
    WriteFile(hFile, (LPSTR)&bmfHeader, sizeof(BITMAPFILEHEADER), &dwBytesWritten, NULL);
    WriteFile(hFile, (LPSTR)&biHeader, sizeof(BITMAPINFOHEADER), &dwBytesWritten, NULL);
    WriteFile(hFile, (LPSTR)lpbitmap, dwBmpSize, &dwBytesWritten, NULL);

    // Pulizia
    GlobalUnlock(hDIB);
    GlobalFree(hDIB);
    CloseHandle(hFile);

    return true;
}

int main() {
    // Esempio di utilizzo:
    // Cerca una finestra con il titolo "Calcolatrice".
    // Se non la trova, cattura l'intero schermo.
    const wchar_t* windowTitle = L"Calcolatrice"; // Titolo in formato wide-character
    const char* outputFilePath = "cattura_finestra.bmp";

    if (CaptureWindow(windowTitle, outputFilePath)) {
        std::cout << "Immagine della finestra salvata con successo in '" << outputFilePath << "'" << std::endl;
    } else {
        std::cerr << "Impossibile salvare l'immagine della finestra." << std::endl;
    }

    return 0;
}
