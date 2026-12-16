/* SPDX-License-Identifier: MIT */
import { derived } from 'svelte/store';
import { createTheme } from './theme';

export type { Theme } from './theme';
export const theme = createTheme('theme');
export const isDark = derived(theme, (value) => value === 'dark');
