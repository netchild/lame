/*
 *  Tables that all encoders share: the flag that says they are complete
 *
 *  Copyright (c) 2026 The LAME project
 *
 *  This library is free software; you can redistribute it and/or
 *  modify it under the terms of the GNU Library General Public
 *  License as published by the Free Software Foundation; either
 *  version 2 of the License, or (at your option) any later version.
 *
 *  This library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *  Library General Public License for more details.
 *
 *  You should have received a copy of the GNU Library General Public
 *  License along with this library; if not, write to the
 *  Free Software Foundation, Inc., 59 Temple Place - Suite 330,
 *  Boston, MA 02111-1307, USA.
 */

/**
 * \file
 * \internal
 * \brief The flag for tables that all encoders share.
 *
 * An encoder that starts fills a set of tables if its flag is not set, and
 * then sets the flag:
 *
 * \code
 * if (!shared_tables_ready(&my_tables_flag)) {
 *     my_tables_init();
 *     shared_tables_set_ready(&my_tables_flag);
 * }
 * \endcode
 *
 * There is no lock, so two threads can fill the tables at the same time, also
 * while an encoder uses them. This is a known and accepted race. It needs
 * tables that depend on constants only, and a fill that writes each element
 * once, with its final value: then a thread reads the same value before and
 * after the write of another one.
 *
 * A build without C11 atomics fills the tables for every encoder.
 */

#ifndef LAME_SHARED_TABLES_H
#define LAME_SHARED_TABLES_H

#include "machine.h"

#ifdef HAVE_C11_ATOMICS
# include <stdatomic.h>
typedef atomic_int shared_tables_flag_t; /**< not 0 when the tables are complete */
#else
typedef int shared_tables_flag_t;        /**< not used without C11 atomics */
#endif


/**
 * \internal
 * \brief Whether a set of tables is complete.
 *
 * The flag is loaded with acquire order: a thread that reads it as set also
 * sees the complete tables.
 * \param flag  the flag of the tables.
 * \return not 0 if the tables are complete, 0 if the caller has to fill them.
 */
inline static int
shared_tables_ready(LAME_UNUSED shared_tables_flag_t *flag)
{
#ifdef HAVE_C11_ATOMICS
    return atomic_load_explicit(flag, memory_order_acquire);
#else
    return 0;
#endif
}


/**
 * \internal
 * \brief Set the flag, after the last table is filled.
 *
 * It is stored with release order, see shared_tables_ready().
 * \param flag  the flag of the tables.
 */
inline static void
shared_tables_set_ready(LAME_UNUSED shared_tables_flag_t *flag)
{
#ifdef HAVE_C11_ATOMICS
    atomic_store_explicit(flag, 1, memory_order_release);
#endif
}

#endif /* LAME_SHARED_TABLES_H */
