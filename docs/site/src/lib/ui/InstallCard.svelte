<!-- SPDX-License-Identifier: MIT -->
<script lang="ts">
	import CopyButton from './CopyButton.svelte';
	import Icon from './Icon.svelte';

	let { name, command }: { name: string; command: string } = $props();
</script>

<CopyButton read={() => command} label="Copy {name} command">
	{#snippet children(copied)}
		<span class="panel-header">
			<span>{name}</span>
			<span class="icon-btn" class:copied>
				<Icon name={copied ? 'check' : 'copy'} size={14} />
			</span>
		</span>
		<span class="install-body panel-body"><code>{command}</code></span>
	{/snippet}
</CopyButton>
