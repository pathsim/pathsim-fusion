<!-- SPDX-License-Identifier: MIT -->
<script lang="ts">
	import { onDestroy, type Snippet } from 'svelte';
	import Icon from './Icon.svelte';
	import { tooltip } from './Tooltip.svelte';

	let { read, label = 'Copy code', children }: {
		read: () => string;
		label?: string;
		children?: Snippet<[boolean]>;
	} = $props();
	let feedback = $state('');
	let reset: ReturnType<typeof setTimeout>;
	const feedbackDuration = 2000;

	async function copy() {
		try {
			await navigator.clipboard.writeText(read());
			feedback = 'Copied!';
		} catch {
			feedback = 'Copy failed';
		}
		clearTimeout(reset);
		reset = setTimeout(() => feedback = '', feedbackDuration);
	}

	onDestroy(() => clearTimeout(reset));
</script>

<button type="button" class={children ? 'install-card tile elevated' : 'icon-btn'} class:copied={feedback === 'Copied!'}
	aria-label={label} use:tooltip={feedback || 'Copy'} onclick={copy}>
	{#if children}
		{@render children(feedback === 'Copied!')}
	{:else}
		<Icon name={feedback === 'Copied!' ? 'check' : 'copy'} />
	{/if}
	<span aria-live="polite">{feedback}</span>
</button>

<style>
	span {
		position: absolute;
		clip-path: inset(50%);
		white-space: nowrap;
	}
</style>
