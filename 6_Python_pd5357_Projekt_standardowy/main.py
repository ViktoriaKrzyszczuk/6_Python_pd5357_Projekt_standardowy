# Import bibliotek:
# pandas - do tworzenia tabeli DataFrame,
# matplotlib - do tworzenia wykresów.

import pandas as pd
import matplotlib.pyplot as plt


# Funkcja oblicza procentową zawartość nukleotydów G i C w sekwencji DNA.

def oblicz_gc(sekwencja):
    g = sekwencja.count("G")
    c = sekwencja.count("C")
    gc = ((g + c) / len(sekwencja)) * 100
    return round(gc, 2)


# Funkcja sprawdza, czy sekwencja zawiera wyłącznie poprawne nukleotydy DNA: A, T, G, C.

def czy_poprawna_sekwencja(sekwencja):
    dozwolone_litery = set("ATGC")
    litery_w_sekwencji = set(sekwencja)
    return litery_w_sekwencji.issubset(dozwolone_litery)


# Funkcja wczytuje sekwencje z pliku FASTA i zapisuje je do słownika.

def wczytaj_fasta(nazwa_pliku):
    sekwencje = {}

    try:
        with open(nazwa_pliku, "r") as plik:
            linie = plik.readlines()

        aktualna_nazwa = ""

        for linia in linie:
            linia = linia.strip()

            if linia.startswith(">"):
                aktualna_nazwa = linia[1:]
            elif linia != "":
                sekwencje[aktualna_nazwa] = linia

        return sekwencje

    except FileNotFoundError:
        print(f"Blad: nie znaleziono pliku {nazwa_pliku}")
        return {}


# Funkcja zwraca długość sekwencji DNA.

def dlugosc_sekwencji(sekwencja):
    return len(sekwencja)


# Funkcja usuwa błędne sekwencje oraz duplikaty.

def oczysc_sekwencje(dane):
    oczyszczone = {}
    widziane_sekwencje = set()

    for nazwa, sekwencja in dane.items():

        if not czy_poprawna_sekwencja(sekwencja):
            print(f"Usunięto błędną sekwencję: {nazwa} -> {sekwencja}")
            continue

        if sekwencja in widziane_sekwencje:
            print(f"Usunięto duplikat: {nazwa} -> {sekwencja}")
            continue

        oczyszczone[nazwa] = sekwencja
        widziane_sekwencje.add(sekwencja)

    return oczyszczone


# Funkcja zamienia słownik z sekwencjami na tabelę DataFrame.

def utworz_dataframe(dane):
    lista_danych = []

    for nazwa, sekwencja in dane.items():
        rekord = {
            "Nazwa": nazwa,
            "Sekwencja": sekwencja,
            "Dlugosc": dlugosc_sekwencji(sekwencja),
            "GC": oblicz_gc(sekwencja)
        }

        lista_danych.append(rekord)

    df = pd.DataFrame(lista_danych)
    return df


# Funkcja prosi użytkownika o podanie własnej sekwencji DNA
# i dopisuje ją do pliku sekwencje.txt.

def dodaj_sekwencje_uzytkownika(nazwa_pliku):
    sekwencja_usera = input("Podaj swoją sekwencję DNA: ")
    sekwencja_usera = sekwencja_usera.upper()

    try:
        with open(nazwa_pliku, "a") as plik:
            plik.write("\n>seq_user\n")
            plik.write(sekwencja_usera + "\n")
    except Exception as e:
        print(f"Blad: nie udalo sie zapisac sekwencji uzytkownika do pliku. {e}")

    return sekwencja_usera


# --------------------------------------------------
# GŁÓWNA CZĘŚĆ PROGRAMU
# --------------------------------------------------

# Pobranie sekwencji od użytkownika.

sekwencja_usera = dodaj_sekwencje_uzytkownika("sekwencje.txt")

# Wczytanie sekwencji z pliku FASTA.

dane = wczytaj_fasta("sekwencje.txt")

# Dodanie sekwencji użytkownika do słownika.

dane["seq_user"] = sekwencja_usera

# Usunięcie błędnych sekwencji oraz duplikatów.

dane = oczysc_sekwencje(dane)

# Wyświetlenie parametrów każdej poprawnej sekwencji.

for nazwa, sekwencja in dane.items():
    print(f"\nNazwa: {nazwa}")
    print(f"Sekwencja: {sekwencja}")
    print(f"Długość: {dlugosc_sekwencji(sekwencja)}")
    print(f"GC%: {oblicz_gc(sekwencja)}")

# Utworzenie tabeli DataFrame.

df = utworz_dataframe(dane)

# Wyświetlenie DataFrame na ekranie.

print("\nDATAFRAME:")
print(df)


# --------------------------------------------------
# WIZUALIZACJE DANYCH
# --------------------------------------------------

# Wykres 1 - histogram długości sekwencji.

plt.hist(df["Dlugosc"])
plt.title("Histogram długości sekwencji")
plt.xlabel("Długość")
plt.ylabel("Liczba sekwencji")
plt.show()


# Wykres 2 - wykres słupkowy zawartości GC.

plt.figure(figsize=(10, 5))
plt.bar(df["Nazwa"], df["GC"])
plt.title("Zawartość GC w sekwencjach")
plt.xlabel("Sekwencja")
plt.ylabel("GC (%)")
plt.xticks(rotation=90)
plt.show()


# Wykres 3 - wykres punktowy przedstawiający zależność
# długości sekwencji od zawartości GC.

plt.scatter(df["Dlugosc"], df["GC"])
plt.title("Zależność długości sekwencji od zawartości GC")
plt.xlabel("Długość sekwencji")
plt.ylabel("GC (%)")
plt.show()
