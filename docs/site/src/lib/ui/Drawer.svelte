<!-- SPDX-License-Identifier: MIT -->
<script lang="ts">
	import { onMount, type Snippet } from 'svelte';
	import Icon from './Icon.svelte';

	let { title, onClose, children }: { title: string; onClose: () => void; children: Snippet } = $props();
	let dialog: HTMLDialogElement;

	onMount(() => {
		dialog.showModal();
		return () => dialog.close();
	});
</script>

<dialog bind:this={dialog} aria-label={title} onclose={onClose}
	onpointerdown={(event) => {
		if (event.target === dialog && event.clientX > dialog.getBoundingClientRect().right) dialog.close();
	}}>
	<header>
		<span>{title}</span>
		<button class="icon-btn" aria-label="Close menu" onclick={() => dialog.close()}>
			<Icon name="x" />
		</button>
	</header>
	<div class="body">{@render children()}</div>
</dialog>

<style>
	dialog {
		position: fixed;
		inset: 0 auto 0 0;
		margin: 0;
		padding: 0;
		width: min(var(--drawer-width), 85vw);
		height: 100dvh;
		max-height: none;
		border: none;
		border-right: 1px solid var(--border);
		background: var(--surface);
		color: var(--text-muted);
	}

	dialog[open] {
		display: flex;
		flex-direction: column;
	}

	dialog::backdrop {
		background: color-mix(in srgb, var(--surface) 50%, transparent);
		backdrop-filter: blur(4px);
	}

	header {
		display: flex;
		align-items: center;
		justify-content: space-between;
		padding: var(--space-sm) var(--space-lg);
		background: var(--surface-raised);
		border-bottom: 1px solid var(--border);
		font-size: var(--font-base);
		font-weight: 600;
		letter-spacing: 0.5px;
		text-transform: uppercase;
	}

	.body {
		overflow-y: auto;
		overscroll-behavior: contain;
	}
</style>
