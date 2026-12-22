////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  platform.h                                                       +------------------------+   //
//  ==========                                                       | Cross platform handler |   //
//                                                                   +------------------------+   //
//  Code: Benjamin Jurke, http://benjaminjurke.net                                                //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  File history:                                                                                 //
//        - 27.04.2010  File created as platform.h                                                //
//                      This file takes care of a couple of definitions and environment variables //
//                      which are compiler and/or platform specific.                              //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////


#ifndef INC_PLATFORM_H
#define INC_PLATFORM_H


// We define the command safe_sprintf which is the ordinary sprintf string formatting command
// but with an additional buffer length check which avoids the buffer overflow errors / security leaks
// quite a number of C/C++ programs suffer from. Output that does not fit is cut off. The sprintf_s
// function of Visual C++ is no replacement, because it ends the program in this case.

#include <cstdio>
#define safe_sprintf snprintf


// Next we have a couple of platform variables, which are just for convenience output

#if defined(_WIN32)
    #define APP_TARGET_OS "Windows"
#elif defined(__unix__)
    #define APP_TARGET_OS "Linux/Unix"
#elif (defined(__APPLE__) && defined(__MACH__))
    #define APP_TARGET_OS "macOS"
#else
    #define APP_TARGET_OS "Unrecognized OS"
#endif

#if (defined(_M_X64) || defined(__amd64__))
    #define APP_ARCH "x86-64 / 64 bit"
#elif defined(__aarch64__) || defined(_M_ARM64)
    #define APP_ARCH "ARM64 / 64 bit"
#elif (defined(__riscv) && (__riscv_xlen == 64))
    #define APP_ARCH "RISC-V / 64 bit"
#elif (defined(_M_IA64))
    #define APP_ARCH "ia64 (Itanium) / 64 bit"
#elif (defined(_M_IX86) || defined (__i386__))
    #define APP_ARCH "i386 / 32 bit"
#else
    #define APP_ARCH "Unrecognized"
#endif


#endif
