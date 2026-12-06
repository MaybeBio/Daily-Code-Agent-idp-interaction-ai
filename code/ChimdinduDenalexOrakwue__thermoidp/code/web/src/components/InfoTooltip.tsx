import { useCallback, useEffect, useId, useLayoutEffect, useRef, useState } from 'react';
import { createPortal } from 'react-dom';
import { InfoIcon } from './Icons.tsx';

interface InfoTooltipProps {
  content: string;
  ariaLabel: string;
  title?: string;
  triggerText?: string;
  align?: 'left' | 'right' | 'center';
}

export function InfoTooltip({
  content,
  ariaLabel,
  title,
  triggerText,
  align = 'left',
}: InfoTooltipProps) {
  const [hovered, setHovered] = useState(false);
  const [focused, setFocused] = useState(false);
  const [pinned, setPinned] = useState(false);
  const wrapRef = useRef<HTMLSpanElement | null>(null);
  const triggerRef = useRef<HTMLButtonElement | null>(null);
  const popoverRef = useRef<HTMLSpanElement | null>(null);
  const tipId = useId();

  const open = hovered || focused || pinned;

  const positionPopover = useCallback(() => {
    const trig = triggerRef.current;
    const pop = popoverRef.current;
    if (!trig || !pop) return;

    const tr = trig.getBoundingClientRect();
    const pr = pop.getBoundingClientRect();
    const vw = document.documentElement.clientWidth || window.innerWidth;
    const vh = window.innerHeight;
    const pad = 12;
    const gap = 8;

    let left = tr.left;
    if (align === 'right') {
      left = tr.right - pr.width;
    } else if (align === 'center') {
      left = tr.left + tr.width / 2 - pr.width / 2;
    }
    const maxLeft = Math.max(pad, vw - pad - pr.width);
    left = Math.min(Math.max(left, pad), maxLeft);

    let top = tr.bottom + gap;
    const maxTop = Math.max(pad, vh - pad - pr.height);
    if (top + pr.height > vh - pad) {
      if (tr.top - gap - pr.height >= pad) {
        top = tr.top - gap - pr.height;
      } else {
        top = maxTop;
      }
    }
    top = Math.min(Math.max(top, pad), maxTop);

    pop.style.left = `${Math.floor(left)}px`;
    pop.style.top = `${Math.floor(top)}px`;
  }, [align]);

  useLayoutEffect(() => {
    if (!open) return;
    window.dispatchEvent(new CustomEvent('thermoidp-tooltip-open', { detail: tipId }));
    positionPopover();
    window.addEventListener('resize', positionPopover);
    window.addEventListener('scroll', positionPopover, true);
    return () => {
      window.removeEventListener('resize', positionPopover);
      window.removeEventListener('scroll', positionPopover, true);
    };
  }, [open, positionPopover, tipId]);

  useEffect(() => {
    if (!open) return;
    const handleOtherOpen = (e: Event) => {
      if ((e as CustomEvent<string>).detail !== tipId) {
        setPinned(false);
        setHovered(false);
        setFocused(false);
      }
    };
    const handleOutside = (e: MouseEvent) => {
      const target = e.target as Node;
      if (
        wrapRef.current &&
        !wrapRef.current.contains(target) &&
        (!popoverRef.current || !popoverRef.current.contains(target))
      ) {
        setPinned(false);
        setHovered(false);
        setFocused(false);
      }
    };
    const handleKey = (e: KeyboardEvent) => {
      if (e.key === 'Escape') {
        setPinned(false);
        setHovered(false);
        setFocused(false);
      }
    };
    window.addEventListener('thermoidp-tooltip-open', handleOtherOpen);
    document.addEventListener('mousedown', handleOutside);
    document.addEventListener('keydown', handleKey);
    return () => {
      window.removeEventListener('thermoidp-tooltip-open', handleOtherOpen);
      document.removeEventListener('mousedown', handleOutside);
      document.removeEventListener('keydown', handleKey);
    };
  }, [open, tipId]);

  const popoverNode =
    open && typeof document !== 'undefined'
      ? createPortal(
          <span
            ref={popoverRef}
            id={tipId}
            className="info-popover info-popover-portal"
            role="tooltip"
            onMouseEnter={() => setHovered(true)}
            onMouseLeave={() => setHovered(false)}
          >
            {title && <strong className="info-popover-title">{title}</strong>}
            {content}
          </span>,
          document.body,
        )
      : null;

  return (
    <span
      ref={wrapRef}
      className="info-popover-wrap"
      onMouseEnter={() => setHovered(true)}
      onMouseLeave={() => setHovered(false)}
      onFocus={() => setFocused(true)}
      onBlur={(e) => {
        const next = e.relatedTarget as Node | null;
        if (!wrapRef.current?.contains(next) && !popoverRef.current?.contains(next)) {
          setFocused(false);
        }
      }}
    >
      <button
        ref={triggerRef}
        type="button"
        className={triggerText ? 'info-trigger info-trigger-with-text' : 'info-trigger'}
        aria-label={ariaLabel}
        aria-expanded={open}
        aria-describedby={open ? tipId : undefined}
        onClick={(e) => {
          e.stopPropagation();
          setPinned((v) => !v);
        }}
      >
        {triggerText && <span>{triggerText}</span>}
        <InfoIcon />
      </button>
      {popoverNode}
    </span>
  );
}
