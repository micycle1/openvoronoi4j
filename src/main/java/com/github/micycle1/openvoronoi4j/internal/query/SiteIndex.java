package com.github.micycle1.openvoronoi4j.internal.query;

import java.util.*;

import com.github.micycle1.openvoronoi4j.site.Site;
import com.github.micycle1.openvoronoi4j.site.SiteId;
import com.github.micycle1.openvoronoi4j.topology.Cell;

/** Index each visible cell under every owner and each distinct tag. */
public final class SiteIndex {
	private final Map<SiteId, List<Cell>> byOwner = new HashMap<>();
	private final Map<Object, List<Cell>> byTag = new LinkedHashMap<>();

	public SiteIndex(List<Cell> cells) {
		for (Cell cell : cells) {
			for (Site s : cell.owners()) {
				byOwner.computeIfAbsent(s.id(), k -> new ArrayList<>()).add(cell);
			}
		}
		byOwner.replaceAll((key, value) -> List.copyOf(value));
		for (Cell cell : cells) {
			cell.owners().stream().flatMap(s -> s.tag().stream()).distinct()
					.forEach(tag -> byTag.computeIfAbsent(tag, k -> new ArrayList<>()).add(cell));
		}
		byTag.replaceAll((key, value) -> List.copyOf(value));
	}

	public List<Cell> ownedBy(SiteId id) {
		return byOwner.getOrDefault(id, List.of());
	}

	public List<Cell> tagged(Object tag) {
		return byTag.getOrDefault(Objects.requireNonNull(tag), List.of());
	}

	public Map<Object, List<Cell>> groups() {
		return Collections.unmodifiableMap(byTag);
	}
}
