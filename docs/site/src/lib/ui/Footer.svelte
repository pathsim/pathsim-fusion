<!-- SPDX-License-Identifier: MIT -->
<script lang="ts">
	import type { Snippet } from 'svelte';

	interface Props {
		links: { href: string; label: string }[];
		note: string;
		children?: Snippet;
	}

	let { links, note, children }: Props = $props();
</script>

<footer>
	{@render children?.()}
	<nav aria-label="Footer">
		{#each links as link}
			<a href={link.href}>{link.label}</a>
		{/each}
	</nav>
	<p>{note}</p>
</footer>

<style>
	footer {
		display: grid;
		justify-items: center;
		gap: var(--space-md);
		padding: var(--space-xl) var(--space-md);
		border-top: 1px solid var(--border);
		text-align: center;
		font-size: var(--font-sm);
		color: var(--text-muted);
	}

	nav {
		display: flex;
		flex-wrap: wrap;
		justify-content: center;
		gap: var(--space-sm) var(--space-lg);
	}

	a {
		color: inherit;
		font-weight: 500;
		text-decoration: none;
		transition: color var(--transition-fast);
	}

	a:is(:hover, :focus-visible) {
		color: var(--link);
		text-decoration: underline;
		text-underline-offset: var(--space-xs);
	}

	p {
		margin: 0;
		text-wrap: balance;
	}
</style>
