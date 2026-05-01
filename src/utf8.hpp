#pragma once
#include <windows.h>

struct Utf8Init {
    Utf8Init() {
        SetConsoleOutputCP(CP_UTF8);
        SetConsoleCP(CP_UTF8);
    }
};

static Utf8Init utf8_init;