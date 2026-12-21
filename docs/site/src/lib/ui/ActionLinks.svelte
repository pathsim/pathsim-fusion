<!-- SPDX-License-Identifier: MIT -->
<script lang="ts">
	import Icon from './Icon.svelte';

	let { links }: { links: { href: string; label: string; icon: string }[] } = $props();
</script>

<nav class="actions" aria-label="Quick links">
	{#each links as item}
		<a class="action-card" href={item.href}>
			<Icon name={item.icon} size={20} />
			<span class="action-label">{item.label}</span>
		</a>
	{/each}
</nav>

<style>
	.actions {
		display: flex;
		flex-wrap: wrap;
		align-items: start;
		justify-content: center;
		gap: var(--space-xs);
	}
</style>
