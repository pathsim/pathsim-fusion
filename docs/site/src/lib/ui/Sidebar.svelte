<!-- SPDX-License-Identifier: MIT -->
<script module lang="ts">
	export interface SidebarGroup {
		title?: string;
		items: { label: string; href: string; icon?: string; current?: boolean }[];
	}
</script>

<script lang="ts">
	import Icon from './Icon.svelte';

	let { groups, label }: { groups: SidebarGroup[]; label: string } = $props();
</script>

<nav class="sidebar" aria-label={label}>
	{#each groups as group}
		<div class="group">
			{#if group.title}<h2>{group.title}</h2>{/if}
			{#each group.items as item}
				<a href={item.href} aria-current={item.current ? 'page' : undefined}>
					{#if item.icon}<Icon name={item.icon} />{/if}
					<span>{item.label}</span>
				</a>
			{/each}
		</div>
	{/each}
</nav>

<style>
	.sidebar {
		color: var(--text-muted);
		background: var(--surface);
		font-size: var(--font-base);
		line-height: 1.4;
	}

	.group {
		display: grid;
		gap: var(--space-xs);
		padding: var(--space-md);
	}

	.group + .group { border-top: 1px solid var(--border); }

	h2, a {
		margin: 0;
		padding: var(--space-sm) var(--space-md);
	}

	h2 {
		font-size: inherit;
		font-weight: 600;
		letter-spacing: 0.5px;
		text-transform: uppercase;
	}

	a {
		display: flex;
		align-items: center;
		gap: var(--space-sm);
		border-radius: var(--radius-sm);
		font-weight: 500;
		color: inherit;
		text-decoration: none;
		transition: color var(--transition-fast), background var(--transition-fast);
	}

	a :global(svg) { flex-shrink: 0; }

	a:is(:hover, :focus-visible) {
		background: var(--surface-hover);
		color: var(--text);
	}

	a[aria-current] {
		color: var(--link);
		background: var(--accent-bg);
	}
</style>
